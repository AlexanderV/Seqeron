namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-TRIM-001 (B10 R17-WP6, A23-7) - cutadapt's k-mer pre-filter (`kmer_heuristic.py` create_positions_and_kmers + `_kmer_finder.pyx`
// KmerFinder.kmers_present, identical in cutadapt 4.4 and 5.2). Every SingleAdapter first asks `kmer_finder.kmers_present(read)` and returns
// "no match" when no required k-mer occurs at its position; the aligner only runs on the survivors. The filter is NOT exact: a read that lies
// completely inside an anchored-by-nothing adapter (-b / ;anywhere), or an alignment whose indel shifts the second chunk out of its search
// window (for example `-g XADAPTER` with an insertion at the 5' end), is accepted by the aligner but rejected by the filter, so real cutadapt
// reports no match. Real cutadapt 4.4 (apt) was run on 400 generated option sets: 4 of 4800 reads differ without the filter, 0 with it.
public static partial class SequenceAssembler
{
    /// <summary>cutadapt <c>KmerFinder</c>: <c>(start, stop, kmers)</c> search sets of which at least one k-mer must occur inside the window.</summary>
    private sealed class AdapterKmerFilter
    {
        private const int MaxWordSize = 64;
        private readonly (int Start, int? Stop, string[] Kmers)[] _entries;
        private readonly byte[]? _refTable, _queryTable;

        private AdapterKmerFilter((int, int?, string[])[] entries, bool refWildcards, bool queryWildcards)
        {
            _entries = entries;
            // _match_tables.py matches_lookup: (neither) upper-case equality; (ref) IUPAC vs ACGT; (query) ACGT vs IUPAC; (both) IUPAC vs IUPAC; compare with &
            if (refWildcards || queryWildcards)
            {
                _refTable = refWildcards ? AdapterIupacTable : AdapterAcgtTable;
                _queryTable = queryWildcards ? AdapterIupacTable : AdapterAcgtTable;
            }
        }

        /// <summary>Builds the filter of an adapter; <c>null</c> = cutadapt's <c>MockKmerFinder</c> (no filtering; also used when a k-mer is longer than 64 bases).</summary>
        public static AdapterKmerFilter? Create(string adapter, int minOverlap, double errorRate, bool backAdapter, bool frontAdapter, bool internalMatch,
            bool refWildcards, bool queryWildcards)
        {
            var entries = CreatePositionsAndKmers(adapter, minOverlap, errorRate, backAdapter, frontAdapter, internalMatch);
            if (entries.Any(e => e.Kmers.Any(k => k.Length > MaxWordSize)))
                return null;
            return new AdapterKmerFilter(entries, refWildcards, queryWildcards);
        }

        /// <summary>cutadapt <c>KmerFinder.kmers_present</c>.</summary>
        public bool KmersPresent(string read)
        {
            int n = read.Length;
            byte[]? q = null;
            byte[]? upper = null;
            if (_refTable is not null) q = AdapterTranslate(read, _queryTable!);
            else upper = AdapterUpper(read);
            foreach (var (startRaw, stopRaw, kmers) in _entries)
            {
                int start = startRaw;
                if (start < 0)
                    start = Math.Max(0, n + start);
                else if (start > n)
                    continue;
                int stop;
                if (stopRaw is null)
                    stop = n;
                else if (stopRaw < 0)
                {
                    stop = n + stopRaw.Value;
                    if (stop <= 0)
                        continue;
                }
                else
                    stop = Math.Min(n, stopRaw.Value);
                if (stop - start <= 0)
                    continue;
                foreach (string kmer in kmers)
                {
                    byte[] r = _refTable is not null ? AdapterTranslate(kmer, _refTable) : AdapterUpper(kmer);
                    for (int p = start; p + r.Length <= stop; p++)
                    {
                        bool ok = true;
                        for (int i = 0; i < r.Length && ok; i++)
                            ok = _refTable is not null ? (r[i] & q![p + i]) != 0 : r[i] == upper![p + i];
                        if (ok)
                            return true;
                    }
                }
            }

            return false;
        }

        // Python slice adapter[:n] clamps n to the adapter length
        private static string Prefix(string s, int n) => s[..Math.Min(n, s.Length)];

        private static string ReverseText(string s)
        {
            var a = s.ToCharArray();
            Array.Reverse(a);
            return new string(a);
        }

        // kmer_heuristic.py kmer_chunks: almost equal sized chunks, the first (len % chunks) chunks one longer
        private static IEnumerable<string> KmerChunks(string sequence, int chunks)
        {
            int size = sequence.Length / chunks, remainder = sequence.Length % chunks, offset = 0;
            var set = new HashSet<string>();
            for (int c = 0; c < chunks; c++)
            {
                int len = c < remainder ? size + 1 : size;
                set.Add(sequence.Substring(offset, len));
                offset += len;
            }

            return set;
        }

        // kmer_heuristic.py create_back_overlap_searchsets
        private static List<(int Start, int? Stop, HashSet<string> Kmers)> BackOverlapSearchSets(string adapter, int minOverlap, double errorRate)
        {
            int adapterLength = adapter.Length;
            var errorLengths = new List<(int Errors, int Length)>();
            int maxError = 0;
            var sets = new List<(int, int?, HashSet<string>)>();
            for (int i = 0; i <= adapterLength; i++)
                if ((int)(i * errorRate) > maxError)
                {
                    errorLengths.Add((maxError, i - 1));
                    maxError++;
                }

            errorLengths.Add((maxError, adapterLength));
            int minimumLength = minOverlap;
            foreach (var (maxErrors, length) in errorLengths)
            {
                if (minimumLength > length)
                    continue;
                if (maxErrors == 0)
                {
                    // directly matching 1-4-mers: a 3-mer evaluated in several positions has too high a false-positive probability
                    const int minOverlapKmerLength = 5;
                    if (minimumLength < minOverlapKmerLength)
                    {
                        for (int i = minimumLength; i < minOverlapKmerLength; i++)
                            sets.Add((-i, null, new HashSet<string> { Prefix(adapter, i) }));
                        minimumLength = minOverlapKmerLength;
                    }
                }

                sets.Add((-length, null, new HashSet<string>(KmerChunks(Prefix(adapter, minimumLength), maxErrors + 1))));
                minimumLength = length + 1;
            }

            return sets;
        }

        // kmer_heuristic.py create_positions_and_kmers (+ remove_redundant_kmers / minimize_kmer_search_list)
        private static (int Start, int? Stop, string[] Kmers)[] CreatePositionsAndKmers(string adapter, int minOverlap, double errorRate,
            bool backAdapter, bool frontAdapter, bool internalMatch)
        {
            int maxErrors = (int)(adapter.Length * errorRate);
            var searchSets = new List<(int Start, int? Stop, HashSet<string> Kmers)>();
            if (backAdapter)
                searchSets.AddRange(BackOverlapSearchSets(adapter, minOverlap, errorRate));
            if (frontAdapter)
            {
                // the front adapter code is the back adapter code on the reversed adapter with reversed k-mers and mirrored positions
                foreach (var (start, _, kmers) in BackOverlapSearchSets(ReverseText(adapter), minOverlap, errorRate))
                    searchSets.Add((0, -start, new HashSet<string>(kmers.Select(ReverseText))));
            }

            if (internalMatch)
                searchSets.Add((0, null, new HashSet<string>(KmerChunks(adapter, maxErrors + 1))));

            var byKmer = new Dictionary<string, List<(int Start, int? Stop)>>();
            var order = new List<string>();
            foreach (var (start, stop, kmers) in searchSets)
                foreach (string kmer in kmers)
                {
                    if (!byKmer.TryGetValue(kmer, out var list))
                        byKmer[kmer] = list = new List<(int, int?)>();
                    if (list.Count == 0) order.Add(kmer);
                    list.Add((start, stop));
                }

            var minimized = new List<(string Kmer, int Start, int? Stop)>();
            foreach (string kmer in order)
            {
                var positions = byKmer[kmer];
                if (positions.Count == 1)
                {
                    minimized.Add((kmer, positions[0].Start, positions[0].Stop));
                    continue;
                }

                if (positions.Contains((0, null)))
                {
                    minimized.Add((kmer, 0, null));
                    continue;
                }

                var front = positions.Where(p => p.Start == 0).ToList();
                var back = positions.Where(p => p.Stop is null).ToList();
                var middle = positions.Where(p => p.Start != 0 && p.Stop is not null).ToList();
                // cutadapt raises NotImplementedException for searches starting in the middle; they are kept as they are here
                foreach (var m in middle)
                    minimized.Add((kmer, m.Start, m.Stop));
                if (front.Count > 0)
                    minimized.Add((kmer, 0, front.Max(p => p.Stop!.Value)));
                if (back.Count > 0)
                    minimized.Add((kmer, back.Min(p => p.Start), null));
            }

            return minimized.GroupBy(m => (m.Start, m.Stop)).Select(g => (g.Key.Start, g.Key.Stop, g.Select(m => m.Kmer).ToArray())).ToArray();
        }
    }
}
