using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;

namespace Seqeron.Genomics.Analysis;

/// <summary>Options of <see cref="PrositeProfile.FindMatches"/>. The default instance is <c>pfscan</c> without options.</summary>
/// <param name="Level"><c>-C</c>: cut-off level whose score selects the matches. When the profile has no such level, the
/// next higher one is used for a negative and the next lower one for a positive value.</param>
/// <param name="NormalizationMode"><c>-M</c>: normalization mode; <c>null</c> = the one with the lowest
/// <see cref="PrositeProfileNormalization.Priority"/>, on equal priority the lowest mode number.</param>
/// <param name="UseRawScores"><c>-r</c>: compare raw scores with <see cref="PrositeProfileCutOff.Score"/>; matches get no
/// normalized score.</param>
/// <param name="BestOnly"><c>-u</c>: only the best match (<c>DISJOINT=UNIQUE</c>).</param>
/// <param name="RawCutOff"><c>pfsearch -C</c> with an integer: select by this raw score instead of <paramref name="Level"/>.</param>
public sealed record PrositeProfileScanOptions(
    int Level = 0,
    int? NormalizationMode = null,
    bool UseRawScores = false,
    bool BestOnly = false,
    int? RawCutOff = null);

/// <summary>A match of a generalized profile in a sequence.</summary>
/// <param name="Start">First matched residue, 0-based (pfscan prints 1-based positions).</param>
/// <param name="End">Last matched residue, 0-based inclusive.</param>
/// <param name="ProfileStart">First matched profile position, 1-based.</param>
/// <param name="ProfileEnd">Last matched profile position, 1-based. pfscan <c>-z</c> prints it as an offset from the end
/// (<c>ProfileEnd − Length − 1</c>, so -1 is the last position).</param>
/// <param name="RawScore">Alignment score.</param>
/// <param name="NormalizedScore">Normalized score, in PROSITE −log10 of the expected number of random matches per residue
/// searched; <c>null</c> for raw-score searches and profiles without normalization.</param>
/// <param name="Level">Highest cut-off level reached; <c>null</c> when none is (pfscan <c>-l</c>: <c>NA</c>).</param>
/// <param name="LevelText">Text of that level, e.g. <c>!</c> (a sure match) or <c>?</c> (a weak one); empty without level.</param>
/// <param name="Alignment">Alignment in PSA format (pfscan <c>-x</c>) over the whole profile: upper case = residue on a match
/// position, lower case = inserted residue, <c>-</c> = profile position without residue.</param>
public sealed record PrositeProfileMatch(
    int Start,
    int End,
    int ProfileStart,
    int ProfileEnd,
    int RawScore,
    double? NormalizedScore,
    int? Level,
    string LevelText,
    string Alignment);

public sealed partial class PrositeProfile
{
    /// <summary>Sources of a state transition, in the bit order of a trace cell.</summary>
    private enum Source
    {
        Begin,
        Match,
        Insert,
        Deletion,
    }

    /// <summary>
    /// A column of the path matrix: an insert position of the profile, and the match position that follows it. For a
    /// linear profile column i is insert position i. See <see cref="LayOutColumns"/> for circular ones.
    /// </summary>
    private readonly record struct Column(
        int Position, int Next, bool CanBegin, bool CanEnd, bool InsertIsProtected, bool NextMatchIsProtected);

    private readonly record struct Optimum(int Score, int Column, int SequenceEnd);

    /// <summary>
    /// Finds the disjoint matches of the profile with a score at or above a cut-off, as <c>pfscan</c> does.
    /// </summary>
    /// <remarks>
    /// <para>The best alignment under the scoring system of the generalized profile syntax (Section 1.2) is computed by
    /// dynamic programming over the states match, insert and deletion; then the residues on its protected profile positions
    /// N1–N2 are barred from these positions and the search is repeated (Waterman &amp; Eggert 1987, with the disjointness
    /// definition <c>PROTECT</c>) until the score falls below the cut-off. An alignment has to reach the protected area.</para>
    /// <para>Conventions the syntax leaves open follow pfscan 2.3 (pftools 3.2.12), run as a program: among equally good
    /// alignments the first end and then the last start is taken; normalized scores are single precision, the cut-off is
    /// converted into the smallest raw score that reaches it.</para>
    /// </remarks>
    /// <param name="sequence">Sequence, any case. Characters outside <see cref="Alphabet"/> get the scores M0 and I0.</param>
    /// <param name="options">Cut-off and score options; null = defaults.</param>
    /// <returns>Matches by start position (pfscan lists them in the order in which its algorithm completes them).</returns>
    /// <exception cref="ArgumentException">The profile has no usable normalization with the requested mode.</exception>
    public IReadOnlyList<PrositeProfileMatch> FindMatches(string sequence, PrositeProfileScanOptions? options = null)
    {
        options ??= new PrositeProfileScanOptions();
        PrositeProfileNormalization? normalization = SelectNormalization(options);
        if (string.IsNullOrEmpty(sequence))
            return [];

        int cutOff = options.RawCutOff ?? RawCutOff(SelectCutOff(options.Level), normalization, sequence.Length);
        int[] residues = Encode(sequence);
        var barred = new bool[residues.Length];
        var matches = new List<PrositeProfileMatch>();
        bool more = true;
        while (more && FindBest(residues, barred) is { } best && best.Score >= cutOff)
        {
            PrositeProfileMatch match = TraceBack(sequence, residues, barred, best, normalization, out bool barsResidues);
            if (match.End >= match.Start)
                matches.Add(match);

            // An alignment without a residue on a protected position bars nothing and would be found again for ever.
            more = barsResidues && !_unique && !options.BestOnly;
        }

        return matches.OrderBy(m => m.Start).ThenBy(m => m.End).ToList();
    }

    /// <summary>
    /// The best match of the profile whatever its score (<c>pfscan -a</c>), or null when the sequence is empty or cannot be
    /// aligned at all.
    /// </summary>
    /// <inheritdoc cref="FindMatches"/>
    public PrositeProfileMatch? FindBestMatch(string sequence, PrositeProfileScanOptions? options = null) =>
        FindMatches(sequence, (options ?? new PrositeProfileScanOptions()) with { BestOnly = true, RawCutOff = int.MinValue })
            .SingleOrDefault();

    #region Cut-offs

    /// <summary>
    /// The normalization to use, or null for raw scores. As in pfscan only modes with a normalized cut-off at level 0 count,
    /// so the heuristic modes (<c>MODE=-1</c>) of PROSITE never do.
    /// </summary>
    private PrositeProfileNormalization? SelectNormalization(PrositeProfileScanOptions options)
    {
        IReadOnlyDictionary<int, double> cutOffs = CutOffs.Single(c => c.Level == 0).NormalizedScores;
        List<PrositeProfileNormalization> usable = Normalizations.Where(n => n.Mode > 0 && cutOffs.ContainsKey(n.Mode)).ToList();
        PrositeProfileNormalization? selected = options.NormalizationMode is { } mode
            ? usable.Find(n => n.Mode == mode)
                ?? throw new ArgumentException($"The profile has no normalization mode {mode} with a cut-off at level 0.", nameof(options))
            : usable.OrderBy(n => n.Priority).ThenBy(n => n.Mode).FirstOrDefault();
        return options.UseRawScores ? null : selected;
    }

    private PrositeProfileCutOff SelectCutOff(int level) =>
        level < 0
            ? CutOffs.Last(c => c.Level >= level)
            : CutOffs.First(c => c.Level <= level);

    /// <summary>Smallest raw score that is accepted at <paramref name="cutOff"/>.</summary>
    private static int RawCutOff(PrositeProfileCutOff cutOff, PrositeProfileNormalization? normalization, int sequenceLength) =>
        normalization is not null && cutOff.NormalizedScores.TryGetValue(normalization.Mode, out double score)
            ? normalization.SmallestRawScore(score, sequenceLength)
            : cutOff.Score;

    private PrositeProfileCutOff? LevelReached(int rawScore, PrositeProfileNormalization? normalization, double? normalizedScore) =>
        CutOffs.FirstOrDefault(c =>
            normalization is not null && c.NormalizedScores.TryGetValue(normalization.Mode, out double score)
                ? normalizedScore >= (float)score
                : rawScore >= c.Score);

    #endregion

    #region Dynamic programming

    private int[] Encode(string sequence)
    {
        var residues = new int[sequence.Length];
        for (int i = 0; i < residues.Length; i++)
        {
            int index = Alphabet.IndexOf(SequenceCase.ToUpperAscii(sequence[i]));
            residues[i] = index < 0 ? Alphabet.Length : index;
        }

        return residues;
    }

    /// <summary>
    /// Columns of the path matrix. An alignment must reach the protected area, so in a linear profile it cannot end before
    /// N1 or begin at or after N2. In a circular profile a path can also begin after N2 and run into the next copy: the
    /// columns from N2 round to N1 − 1 come twice, first for paths that have not reached the protected area yet.
    /// </summary>
    private Column[] LayOutColumns()
    {
        int first = _unique ? 0 : _protectedFirst;
        int last = _unique ? Length : _protectedLast;
        bool Protects(int matchPosition) => !_unique && matchPosition >= first && matchPosition <= last;
        Column Create(int position, int next, bool canBegin, bool canEnd) =>
            new(position, next, canBegin, canEnd, Protects(position) && Protects(position + 1), Protects(position + 1));

        if (!IsCircular)
            return Enumerable.Range(0, Length + 1)
                .Select(i => Create(i, i < Length ? i + 1 : -1, _unique || i < last, _unique || i >= first))
                .ToArray();

        if (_unique)
            return Enumerable.Range(0, Length).Select(i => Create(i, (i + 1) % Length, true, true)).ToArray();

        int lead = Length + first - last;
        var columns = new Column[lead + Length];
        for (int c = 0; c < columns.Length; c++)
        {
            int position = (c < lead ? last + c : first + c - lead) % Length;
            int next = c + 1 < columns.Length ? c + 1 : lead;
            bool canBegin = c < lead || (position >= first && position < last);
            columns[c] = Create(position, next, canBegin, c >= lead);
        }

        return columns;
    }

    private Optimum? FindBest(int[] residues, bool[] barred)
    {
        Optimum best = Align(residues, barred, residues.Length, null);
        return best.Score > Forbidden / 2 ? best : null;
    }

    /// <summary>
    /// Fills the path matrix sequence position by sequence position. For each cell, <paramref name="trace"/> receives the
    /// optimal sources of the four targets M, I, D, E (bit <c>4·source + target</c>), restricted to the paths with the last start.
    /// </summary>
    /// <param name="residues">Alphabet indices of the sequence.</param>
    /// <param name="barred">Residues that may not lie on protected profile positions.</param>
    /// <param name="lastRow">Last sequence position to fill.</param>
    /// <param name="trace">Optimal sources by cell; null when only the score is needed.</param>
    private Optimum Align(int[] residues, bool[] barred, int lastRow, Trace? trace)
    {
        Column[] columns = _columns;
        int width = columns.Length;
        Vector128<int> forbidden = Vector128.Create(Forbidden);
        ReadOnlySpan<Vector128<int>> transitions = MemoryMarshal.Cast<int, Vector128<int>>(_transitions);
        var current = new Row(width);
        var next = new Row(width);
        var deletions = new Arrivals(width);
        current.Match.Clear();
        current.Insert.Clear();
        Span<int> starts = stackalloc int[4];
        var best = new Optimum(Forbidden, 0, 0);

        for (int j = 0; j <= lastRow; j++)
        {
            bool atEnd = j == residues.Length;
            int residue = atEnd ? 0 : residues[j];
            bool isBarred = !atEnd && barred[j];
            deletions.Clear();
            next.Match.Clear();

            // A deletion that runs over the end of a circular profile re-enters earlier columns, which are then redone once.
            bool redone = false;
            int nextColumn = 0;
            while (nextColumn < width)
            {
                int c = nextColumn++;
                Column column = columns[c];
                InsertScores insert = _inserts[column.Position];
                ReadOnlySpan<Vector128<int>> from = transitions.Slice(column.Position * 4, 4);
                int begin = j == 0 ? insert.B0 : insert.B1;
                Vector128<int> viaBegin = Vector128.Create(column.CanBegin ? begin : Forbidden) + from[(int)Source.Begin];
                Vector128<int> viaMatch = Vector128.Create(current.Match.Scores[c]) + from[(int)Source.Match];
                Vector128<int> viaInsert = Vector128.Create(current.Insert.Scores[c]) + from[(int)Source.Insert];
                Vector128<int> viaDeletion = Vector128.Create(deletions.Scores[c]) + from[(int)Source.Deletion];
                Vector128<int> scores = Vector128.Max(Vector128.Max(viaBegin, viaMatch), Vector128.Max(viaInsert, viaDeletion));

                if (trace is not null)
                {
                    uint sources = Vector128.Equals(scores, viaBegin).ExtractMostSignificantBits()
                        | (Vector128.Equals(scores, viaMatch).ExtractMostSignificantBits() << 4)
                        | (Vector128.Equals(scores, viaInsert).ExtractMostSignificantBits() << 8)
                        | (Vector128.Equals(scores, viaDeletion).ExtractMostSignificantBits() << 12);
                    trace.Sources[j * width + c] = KeepLastStarts(
                        sources, [j, current.Match.Starts[c], current.Insert.Starts[c], deletions.Starts[c]], starts);
                }

                scores = Vector128.Max(scores, forbidden);
                if (column.CanEnd)
                {
                    int score = scores[3] + (atEnd ? insert.E0 : insert.E1);
                    if (score > best.Score)
                        best = new Optimum(score, c, j);
                }

                if (!atEnd)
                {
                    next.Insert.Scores[c] = isBarred && column.InsertIsProtected
                        ? Forbidden
                        : Math.Max(Forbidden, scores[1] + insert.Residues[residue]);
                    next.Insert.Starts[c] = starts[1];
                }

                if (column.Next < 0)
                    continue;

                MatchScores match = _matches[column.Position];
                bool wraps = column.Next <= c;
                if (!atEnd && !(isBarred && column.NextMatchIsProtected)
                    && next.Match.Offer(column.Next, scores[0] + match.Residues[residue], starts[0])
                    && trace is not null && column.Next == trace.WrapColumn)
                {
                    trace.MatchWraps[j + 1] = wraps;
                }

                if (!deletions.Offer(column.Next, scores[2] + match.Deletion, starts[2]))
                    continue;

                if (trace is not null && column.Next == trace.WrapColumn)
                    trace.DeletionWraps[j] = wraps;
                if (wraps && !redone)
                {
                    redone = true;
                    nextColumn = column.Next;
                }
            }

            (current, next) = (next, current);
        }

        return best;
    }

    /// <summary>Of the equally good <paramref name="sources"/> of each target, keeps those whose path starts last.</summary>
    private static ushort KeepLastStarts(uint sources, ReadOnlySpan<int> sourceStarts, Span<int> targetStarts)
    {
        for (int target = 0; target < 4; target++)
        {
            int last = -1;
            for (int source = 0; source < 4; source++)
            {
                if ((sources >> (4 * source + target) & 1) != 0)
                    last = Math.Max(last, sourceStarts[source]);
            }

            for (int source = 0; source < 4; source++)
            {
                if (sourceStarts[source] != last)
                    sources &= ~(1u << (4 * source + target));
            }

            targetStarts[target] = last;
        }

        return (ushort)sources;
    }

    /// <summary>
    /// Reconstructs the alignment that ends at <paramref name="best"/>, and bars the residues on its protected positions.
    /// </summary>
    private PrositeProfileMatch TraceBack(
        string sequence, int[] residues, bool[] barred, Optimum best, PrositeProfileNormalization? normalization, out bool barsResidues)
    {
        var trace = new Trace(best.SequenceEnd + 1, _columns.Length, _columns[^1].Next);
        Align(residues, barred, best.SequenceEnd, trace);

        var symbols = new List<char>();
        barsResidues = false;
        int j = best.SequenceEnd;
        int c = best.Column;
        int target = 3;
        while (true)
        {
            Source source = FirstSource(trace.Sources[j * _columns.Length + c] >> target);
            if (source == Source.Begin)
                break;

            target = source - Source.Match;
            if (source == Source.Insert)
            {
                symbols.Add(SequenceCase.ToLowerAscii(sequence[--j]));
                Bar(j, _columns[c].InsertIsProtected, ref barsResidues);
                continue;
            }

            bool isMatch = source == Source.Match;
            c = trace.PreviousColumn(c, isMatch ? trace.MatchWraps[j] : trace.DeletionWraps[j]);
            if (isMatch)
            {
                symbols.Add(SequenceCase.ToUpperAscii(sequence[--j]));
                Bar(j, _columns[c].NextMatchIsProtected, ref barsResidues);
            }
            else
            {
                symbols.Add('-');
            }
        }

        symbols.Reverse();
        int profileStart = _columns[c].Position % Length + 1;
        int endPosition = _columns[best.Column].Position;
        int profileEnd = endPosition == 0 ? Length : endPosition;
        double? normalized = normalization?.Normalize(best.Score, sequence.Length);
        PrositeProfileCutOff? level = LevelReached(best.Score, normalization, normalized);
        return new PrositeProfileMatch(
            j, best.SequenceEnd - 1, profileStart, profileEnd, best.Score, normalized, level?.Level, level?.Text ?? "",
            string.Concat(new string('-', profileStart - 1), new string([.. symbols]), new string('-', Length - profileEnd)));

        void Bar(int residue, bool isProtected, ref bool any)
        {
            barred[residue] |= isProtected;
            any |= isProtected;
        }
    }

    /// <summary>Preference among equally good sources: begin, insert, match, deletion (as pfscan).</summary>
    private static Source FirstSource(int sources)
    {
        if ((sources & 1) != 0)
            return Source.Begin;
        if ((sources & 1 << 8) != 0)
            return Source.Insert;
        return (sources & 1 << 4) != 0 ? Source.Match : Source.Deletion;
    }

    /// <summary>Best scores, and starts, of the paths that arrive in the columns of one row in the same state.</summary>
    private sealed class Arrivals(int width)
    {
        public readonly int[] Scores = new int[width];
        public readonly int[] Starts = new int[width];

        public void Clear() => Array.Fill(Scores, Forbidden);

        /// <summary>Records a path if it is better than the present one, or as good and starting no earlier.</summary>
        public bool Offer(int column, int score, int start)
        {
            if (score < Scores[column] || (score == Scores[column] && start < Starts[column]))
                return false;
            Scores[column] = score;
            Starts[column] = start;
            return true;
        }
    }

    private sealed class Row(int width)
    {
        public readonly Arrivals Match = new(width);
        public readonly Arrivals Insert = new(width);
    }

    /// <summary>
    /// Optimal sources of every cell. In a circular profile the column <paramref name="wrapColumn"/> can also be entered
    /// from the last column; for each row the trace holds which way the match and the deletion path came.
    /// </summary>
    private sealed class Trace(int rows, int width, int wrapColumn)
    {
        public readonly ushort[] Sources = new ushort[rows * width];
        public readonly bool[] MatchWraps = new bool[rows + 1];
        public readonly bool[] DeletionWraps = new bool[rows];

        public int WrapColumn { get; } = wrapColumn;

        public int PreviousColumn(int column, bool wraps) => column == WrapColumn && wraps ? width - 1 : column - 1;
    }

    #endregion
}
