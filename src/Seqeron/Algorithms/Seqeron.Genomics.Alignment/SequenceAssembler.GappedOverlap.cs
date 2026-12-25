using System.Text;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region Gapped overlaps (ABySS alignOverlap) and EMBOSS merger

    /// <summary>
    /// A gapped suffix/prefix overlap between two reads, found by <see cref="OverlapAlignment"/>
    /// (<see cref="OverlapAlignment.OverlapMode.SuffixPrefix"/>).
    /// </summary>
    /// <param name="ReadIndex1">Index of the read whose suffix overlaps.</param>
    /// <param name="ReadIndex2">Index of the read whose prefix overlaps.</param>
    /// <param name="Position1">0-based start of the overlap in read 1 (it runs to the end of read 1).</param>
    /// <param name="Length1">Bases of read 1 in the overlap (<c>|read1| − Position1</c>).</param>
    /// <param name="Length2">Bases of read 2 in the overlap (the overlap is the prefix of read 2 of this length).</param>
    /// <param name="Columns">Alignment columns, gap columns included.</param>
    /// <param name="Matches">Columns whose two bases are compatible.</param>
    /// <param name="Score">Alignment score.</param>
    /// <param name="AlignedRead1">Gapped (<c>-</c>) overlap region of read 1.</param>
    /// <param name="AlignedRead2">Gapped (<c>-</c>) overlap region of read 2.</param>
    public readonly record struct GappedOverlap(
        int ReadIndex1,
        int ReadIndex2,
        int Position1,
        int Length1,
        int Length2,
        int Columns,
        int Matches,
        double Score,
        string AlignedRead1,
        string AlignedRead2)
    {
        /// <summary><c>Matches / Columns</c> (ABySS <c>overlap_align::pid</c>).</summary>
        public double Identity => Columns == 0 ? 0 : (double)Matches / Columns;
    }

    /// <summary>
    /// Finds the best-scoring <b>gapped</b> suffix-of-<paramref name="seq1"/> / prefix-of-<paramref name="seq2"/>
    /// overlap with an affine-gap overlap alignment (<see cref="OverlapAlignment"/>, ABySS defaults:
    /// match 5, mismatch −4, gap open −12, gap extend −4 unless <paramref name="scoring"/> is given) and accepts it as
    /// ABySS <c>MergeContigs</c> does: <c>matches ≥ minOverlap</c> and <c>matches / columns ≥ minIdentity</c>.
    /// Unlike <see cref="FindOverlap"/> (Hamming only, longest qualifying length) this tolerates insertions and
    /// deletions; the reported overlap is the optimal-score one, not the longest.
    /// </summary>
    /// <returns>The overlap (read indices 0 and 1), or <c>null</c> if there is none or it fails the thresholds.</returns>
    /// <remarks>
    /// Source: ABySS <c>Align/smith_waterman.cpp</c> <c>alignOverlap</c> (read) and <c>MergePaths/MergeContigs.cpp</c>
    /// (acceptance test, defaults <c>minOverlap = 20</c>, <c>minIdentity = 0.9</c>). Time O(|seq1|·|seq2|).
    /// </remarks>
    /// <exception cref="ArgumentNullException">A sequence is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minOverlap"/> &lt; 1 or <paramref name="minIdentity"/> outside [0, 1].</exception>
    public static GappedOverlap? FindOverlapGapped(
        string seq1, string seq2,
        int minOverlap = 20,
        double minIdentity = 0.9,
        OverlapAlignment.Scoring? scoring = null)
    {
        ValidateOverlapThresholds(minOverlap, minIdentity);
        ArgumentNullException.ThrowIfNull(seq1);
        ArgumentNullException.ThrowIfNull(seq2);
        return GappedOverlapOf(0, 1, seq1, seq2, minOverlap, minIdentity, scoring);
    }

    private static GappedOverlap? GappedOverlapOf(
        int i, int j, string a, string b, int minOverlap, double minIdentity, OverlapAlignment.Scoring? scoring)
    {
        var r = OverlapAlignment.Align(a, b, OverlapAlignment.OverlapMode.SuffixPrefix, scoring);
        if (r is null || r.Matches < minOverlap || r.Identity < minIdentity) return null;
        return new GappedOverlap(i, j, r.StartA, r.EndA - r.StartA, r.EndB - r.StartB,
            r.Columns, r.Matches, r.Score, r.AlignedA, r.AlignedB);
    }

    /// <summary>
    /// Gapped counterpart of <see cref="FindAllOverlaps(IReadOnlyList{string}, int, double)"/>: for every ordered
    /// pair (i, j), i ≠ j, the <see cref="FindOverlapGapped"/> overlap i → j, in read-i-ascending, read-j-ascending
    /// order. All pairs are aligned (O(N²·L²)); there is no exact-seed prefilter because an indel breaks the
    /// pigeonhole diagonal argument.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentException">A read is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minOverlap"/> &lt; 1 or <paramref name="minIdentity"/> outside [0, 1].</exception>
    public static IReadOnlyList<GappedOverlap> FindAllOverlapsGapped(
        IReadOnlyList<string> reads,
        int minOverlap = 20,
        double minIdentity = 0.9,
        OverlapAlignment.Scoring? scoring = null,
        CancellationToken cancellationToken = default)
    {
        ValidateOverlapThresholds(minOverlap, minIdentity);
        ArgumentNullException.ThrowIfNull(reads);
        RequireNoNullReads(reads, nameof(reads));
        var result = new List<GappedOverlap>();
        for (int i = 0; i < reads.Count; i++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            for (int j = 0; j < reads.Count; j++)
            {
                if (i == j) continue;
                var o = GappedOverlapOf(i, j, reads[i], reads[j], minOverlap, minIdentity, scoring);
                if (o.HasValue) result.Add(o.Value);
            }
        }

        return result;
    }

    // The EMBOSS sequence reader: only letters and '*' survive; X of a nucleotide sequence is N.
    private static string ReadAsEmboss(string sequence, bool protein)
    {
        var kept = new StringBuilder(sequence.Length);
        foreach (char c in sequence)
            if (char.IsAsciiLetter(c) || c == '*')
                kept.Append(protein ? c : c switch { 'X' => 'N', 'x' => 'n', _ => c });
        return kept.ToString();
    }

    /// <summary>
    /// Merges two overlapping sequences like EMBOSS <c>merger</c> (<c>emboss/merger.c</c>): the overlap is
    /// <b>found</b> by an end-gaps-free global alignment (<see cref="OverlapAlignment.OverlapMode.AllEndsFree"/>;
    /// EMBOSS <c>embAlignPathCalc</c>, default matrix <c>EDNAFULL</c> for nucleotide and <c>EBLOSUM62</c> for protein input, gap open 50, gap extend 5, a gap of n costs
    /// open + (n − 1)·extend), then the merged sequence is walked column by column with the
    /// <see cref="MergeContigs(string, string, int, bool)"/> conflict rule extended to gap columns (a column with a
    /// gap takes the base of the better-quality sequence, or nothing when that sequence has the gap). The
    /// unaligned flank of the sequence that extends further is copied on either side; case of the input bases is
    /// kept (EMBOSS lower-cases both inputs and upper-cases the bases it uses).
    /// </summary>
    /// <param name="seq1">First sequence (wins quality ties).</param>
    /// <param name="seq2">Second sequence.</param>
    /// <param name="gapOpen">Gap-opening <b>penalty</b> (positive, EMBOSS <c>-gapopen</c>, default 50).</param>
    /// <param name="gapExtend">Gap-extension <b>penalty</b> (positive, EMBOSS <c>-gapextend</c>, default 5).</param>
    /// <param name="substitution">Substitution score; null = the matrix named by <paramref name="matrix"/> (default <c>EDNAFULL</c>).</param>
    /// <param name="matrix">EMBOSS <c>-datafile</c> matrix name (<see cref="EmbossSubstitutionMatrices.Names"/> or <see cref="EmbossSubstitutionMatrices.ProteinNames"/>);
    /// null (default) = as <c>merger</c> picks it from the type of <paramref name="seq1"/>: <c>EBLOSUM62</c> for a protein (a letter E, F, I, J, L, O, P, Q, Z or <c>*</c>),
    /// else <c>EDNAFULL</c>. Not combinable with <paramref name="substitution"/>.</param>
    /// <remarks>
    /// Without a <paramref name="substitution"/> function the inputs are read as EMBOSS reads them: characters other than letters and <c>*</c> (gaps,
    /// digits, blanks) are removed and, in a nucleotide sequence, <c>X</c> becomes <c>N</c>. With the default matrix a nucleotide first sequence needs a
    /// nucleotide second one (<c>merger</c> refuses it: "Sequence is not nucleic"). The two sequences need not share a long overlap: as in EMBOSS the best-scoring alignment is used however
    /// short, so unrelated inputs are joined at the best 1-column "overlap". Memory O(|seq1|·|seq2|) like EMBOSS.
    /// The right-flank rule of <c>merger_Merge</c> (both flanks non-empty) cannot occur, because the alignment ends
    /// in the last row or column.
    /// </remarks>
    /// <exception cref="ArgumentNullException">A sequence is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A penalty is negative or not finite.</exception>
    public static string MergeSequences(
        string seq1, string seq2,
        double gapOpen = 50, double gapExtend = 5,
        Func<char, char, double>? substitution = null,
        string? matrix = null)
    {
        ArgumentNullException.ThrowIfNull(seq1);
        ArgumentNullException.ThrowIfNull(seq2);
        if (substitution is null)
        {
            bool protein = EmbossSubstitutionMatrices.IsProtein(seq1);
            if (matrix is null && !protein && EmbossSubstitutionMatrices.IsProtein(seq2))
                throw new ArgumentException("seq2 is a protein but seq1 is a nucleotide sequence (EMBOSS merger: sequence is not nucleic).", nameof(seq2));
            seq1 = ReadAsEmboss(seq1, protein);
            seq2 = ReadAsEmboss(seq2, protein || EmbossSubstitutionMatrices.IsProtein(seq2));
            if (matrix is not null || protein)
                substitution = EmbossSubstitutionMatrices.Get(matrix ?? "EBLOSUM62");
        }
        else if (matrix is not null)
        {
            throw new ArgumentException("Give either a substitution function or a matrix name, not both.", nameof(matrix));
        }
        if (!double.IsFinite(gapOpen) || gapOpen < 0)
            throw new ArgumentOutOfRangeException(nameof(gapOpen), gapOpen, "Gap open penalty must be finite and ≥ 0.");
        if (!double.IsFinite(gapExtend) || gapExtend < 0)
            throw new ArgumentOutOfRangeException(nameof(gapExtend), gapExtend, "Gap extend penalty must be finite and ≥ 0.");
        if (seq1.Length == 0) return seq2;
        if (seq2.Length == 0) return seq1;

        var scoring = substitution is null
            ? OverlapAlignment.Scoring.EdnaFull(-gapOpen, -gapExtend)
            : new OverlapAlignment.Scoring(substitution, -gapOpen, -gapExtend);
        var r = OverlapAlignment.Align(seq1, seq2, OverlapAlignment.OverlapMode.AllEndsFree, scoring)!;
        return MergeAlignedColumns(seq1, seq2, r.AlignedA, r.AlignedB, r.StartA, r.StartB);
    }

    /// <summary>
    /// EMBOSS <c>merger_Merge</c> on an alignment: <paramref name="alignedA"/>/<paramref name="alignedB"/> are the
    /// gapped (<c>-</c>) aligned regions starting at <paramref name="start1"/>/<paramref name="start2"/> of the
    /// full sequences <paramref name="a"/>/<paramref name="b"/>.
    /// </summary>
    private static string MergeAlignedColumns(
        string a, string b, string alignedA, string alignedB, int start1, int start2)
    {
        var ms = new StringBuilder(a.Length + b.Length);
        if (start1 > start2) ms.Append(a, 0, start1);
        else if (start2 > start1) ms.Append(b, 0, start2);
        else if (start1 > 0) ms.Append(a, 0, start1); // equal non-empty overhangs: the first sequence

        int apos = start1, bpos = start2;
        for (int i = 0; i < alignedA.Length; i++)
        {
            char p = alignedA[i], q = alignedB[i];
            if (p == GapDash || q == GapDash)
            {
                char chosen = MergerFirstHasBestQuality(a, b, apos, bpos) ? p : q;
                if (chosen != GapDash) ms.Append(chosen);
            }
            else if (SequenceCase.ToUpperAscii(p) == 'N') ms.Append(q);
            else if (SequenceCase.ToUpperAscii(q) == 'N') ms.Append(p);
            else if (SequenceCase.ToUpperAscii(p) != SequenceCase.ToUpperAscii(q))
                ms.Append(MergerFirstHasBestQuality(a, b, apos, bpos) ? p : q);
            else ms.Append(p);

            if (p != GapDash) apos++;
            if (q != GapDash) bpos++;
        }

        int alen = a.Length - apos, blen = b.Length - bpos;
        if (alen > blen) ms.Append(a, apos, alen);
        else if (blen > alen) ms.Append(b, bpos, blen);
        else if (alen > 0) ms.Append(a, apos, alen); // equal non-empty flanks: the first sequence
        return ms.ToString();
    }

    /// <summary>
    /// ABySS <c>createConsensus</c>-style column merge of a gapped overlap alignment
    /// (<c>smith_waterman.cpp</c> <c>Backtrack</c>): a matching column keeps the base (an <c>N</c> takes the other
    /// base), a mismatching column becomes the IUPAC union of the two bases, a gap column keeps the base as
    /// lower case; the case of a column is lower if either base is lower.
    /// </summary>
    internal static string GappedOverlapConsensus(string alignedA, string alignedB)
    {
        var sb = new StringBuilder(alignedA.Length);
        for (int i = 0; i < alignedA.Length; i++)
        {
            char a = alignedA[i], b = alignedB[i];
            if (a == GapDash) { sb.Append(SequenceCase.ToLowerAscii(b)); continue; }
            if (b == GapDash) { sb.Append(SequenceCase.ToLowerAscii(a)); continue; }
            char ua = SequenceCase.ToUpperAscii(a), ub = SequenceCase.ToUpperAscii(b);
            char c;
            if (ua == ub) c = ua;
            else if (ua == 'N') c = ub;
            else if (ub == 'N') c = ua;
            else c = IupacUnion(ua, ub);
            bool lower = char.IsAsciiLetterLower(a) || char.IsAsciiLetterLower(b);
            sb.Append(lower ? SequenceCase.ToLowerAscii(c) : c);
        }

        return sb.ToString();
    }

    private const string IupacByMask = "-ACMGRSVTWYHKDBN"; // index = A1 C2 G4 T8 bit mask

    private static char IupacUnion(char x, char y)
    {
        int mx = OverlapAlignment.IupacMask(x), my = OverlapAlignment.IupacMask(y);
        return mx == 0 || my == 0 ? 'N' : IupacByMask[mx | my];
    }

    #endregion

    #region Gapped OLC layout (star-style progressive glue of the pairwise overlap alignments)

    /// <summary>
    /// Builds the multiple alignment of one OLC layout from the pairwise suffix/prefix overlap alignments of
    /// consecutive path reads and returns its consensus. <paramref name="path"/> are the (oriented) reads in
    /// layout order, <paramref name="links"/>[k] the alignment path[k] → path[k+1], and
    /// <paramref name="contained"/>[k] the ungapped contained reads of path[k] as (residue offset in path[k], read).
    /// Each next read is glued to the profile through the alignment with its predecessor: its overlap residues go to
    /// the predecessor's columns, a residue the predecessor lacks (insertion) opens a new gap column in every
    /// earlier row, and its remaining residues are appended. This is a progressive/star approximation of a true
    /// MSA (the alignments are pairwise, between neighbours only). Consensus = <see cref="ComputeConsensus(IReadOnlyList{string}, double, char)"/>
    /// (Biopython <c>dumb_consensus</c>, gaps skipped) after dropping the columns in which gaps outnumber bases.
    /// </summary>
    private static readonly char[] Bases = Enumerable.Range(33, 94).Select(c => (char)c).Where(c => c != GapDash).ToArray();

    private static string GappedLayoutConsensus(
        IReadOnlyList<string> path, IReadOnlyList<GappedOverlap> links,
        IReadOnlyList<IReadOnlyList<(int At, string Read)>> contained)
    {
        var rows = new List<string>();
        var maps = new List<int[]>();

        void AddContained(IReadOnlyList<(int At, string Read)> list, int[] rootMap, int width)
        {
            foreach (var (at, read) in list)
            {
                var row = new char[width];
                Array.Fill(row, GapDash);
                var map = new int[read.Length];
                for (int i = 0; i < read.Length; i++)
                {
                    map[i] = rootMap[at + i];
                    row[map[i]] = read[i];
                }

                rows.Add(new string(row));
                maps.Add(map);
            }
        }

        int w = path[0].Length;
        rows.Add(path[0]);
        maps.Add(Enumerable.Range(0, w).ToArray());
        AddContained(contained[0], maps[0], w);
        int uRow = 0;

        for (int k = 1; k < path.Count; k++)
        {
            string v = path[k];
            var ov = links[k - 1];
            int[] uMap = maps[uRow];

            // Insertions after old column c: the residues of v that the alignment pairs with a gap of u,
            // and the residues of v after its overlap region.
            var inserts = new SortedDictionary<int, List<int>>();
            var vCol = new int[v.Length];
            Array.Fill(vCol, int.MinValue);
            int uIdx = ov.Position1, vIdx = 0, last = uMap[uIdx];
            for (int c = 0; c < ov.Columns; c++)
            {
                char a = ov.AlignedRead1[c], b = ov.AlignedRead2[c];
                if (a != GapDash) last = uMap[uIdx++];
                if (b == GapDash) continue;
                if (a != GapDash) vCol[vIdx] = last;
                else
                {
                    if (!inserts.TryGetValue(last, out var l)) inserts[last] = l = new List<int>();
                    l.Add(vIdx);
                }

                vIdx++;
            }

            for (; vIdx < v.Length; vIdx++)
            {
                if (!inserts.TryGetValue(last, out var l)) inserts[last] = l = new List<int>();
                l.Add(vIdx);
            }

            // shift[c] = number of columns inserted strictly before old column c.
            var shift = new int[w + 1];
            foreach (var (key, list) in inserts)
                for (int c = key + 1; c <= w; c++) shift[c] += list.Count;
            int newW = w + shift[w];
            for (int r = 0; r < rows.Count; r++)
            {
                var row = new char[newW];
                Array.Fill(row, GapDash);
                for (int c = 0; c < w; c++) row[c + shift[c]] = rows[r][c];
                rows[r] = new string(row);
                for (int i = 0; i < maps[r].Length; i++) maps[r][i] += shift[maps[r][i]];
            }

            var vRow = new char[newW];
            Array.Fill(vRow, GapDash);
            var vMap = new int[v.Length];
            for (int i = 0; i < v.Length; i++)
                if (vCol[i] != int.MinValue)
                    vMap[i] = vCol[i] + shift[vCol[i]]; // old column of the predecessor residue -> new column
            foreach (var (key, list) in inserts)
                for (int t = 0; t < list.Count; t++)
                    vMap[list[t]] = key + shift[key] + 1 + t;
            for (int i = 0; i < v.Length; i++) vRow[vMap[i]] = v[i];
            rows.Add(new string(vRow));
            maps.Add(vMap);
            w = newW;
            uRow = rows.Count - 1;
            AddContained(contained[k], vMap, w);
        }

        // Drop the columns in which gaps outnumber bases among the rows that span them (a read's leading and
        // trailing gaps are no evidence; only gaps between its first and last base count).
        var first = rows.Select(r => r.IndexOfAny(Bases)).ToArray();
        var lastB = rows.Select(r => r.LastIndexOfAny(Bases)).ToArray();
        var keep = new List<int>();
        for (int c = 0; c < w; c++)
        {
            int bases = 0, gaps = 0;
            for (int r = 0; r < rows.Count; r++)
            {
                if (c < first[r] || c > lastB[r]) continue;
                if (rows[r][c] == GapDash) gaps++;
                else bases++;
            }

            if (bases >= gaps) keep.Add(c);
        }

        var kept = rows.Select(r => new string(keep.Select(c => r[c]).ToArray())).ToList();
        return ComputeConsensus(kept, OlcConsensusThreshold);
    }

    #endregion
}
