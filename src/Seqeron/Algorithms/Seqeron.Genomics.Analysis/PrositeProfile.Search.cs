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
/// position, lower case = inserted residue, <c>-</c> = profile position without residue. A letter outside the profile's
/// alphabet is written as pftools write it (<c>X</c>, or <c>N</c> for alphabets of fewer than 20 letters).</param>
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
    /// <summary>
    /// Finds the disjoint matches of the profile with a score at or above a cut-off, as <c>pfscan</c> does.
    /// </summary>
    /// <remarks>
    /// <para>The score of an alignment is the sum of the scores of the generalized profile syntax (Section 1.2); matches are
    /// disjoint in the residues on the protected profile positions N1–N2 (<c>DISJOINT=PROTECT</c>).</para>
    /// <para>The search strategy is that of <c>pfsearch</c> / <c>pfscan</c> 2.3, so that the reported set of matches is theirs.
    /// The path matrix is filled residue by residue; the best alignment seen since the last (re)start is accepted as soon as
    /// no live path entered the protected area at or before its last protected residue; its protected residues are then
    /// barred and the scan resumes at a check point behind it (not at the start of the sequence), and the alignment is
    /// reconstructed in the window between its first and last residue. It is a left-to-right greedy strategy: it can differ
    /// from a repeated search for the globally best alignment, mainly far below the cut-off.</para>
    /// <para>Where pftools stops with <c>Illegal alignment found</c> and lists nothing (the best alignment has no residue
    /// on a protected position; possible only when the profile's <c>B0/B1/E0/E1</c> scores permit it, as in no PROSITE
    /// profile) that alignment is reported after the matches before it, and the search ends.</para>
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
        bool bestOnly = _unique || options.BestOnly;

        // No match without an alignment that reaches the cut-off; a single match is one with the optimal score.
        int optimum = OptimalScore(residues);
        if (optimum < cutOff || optimum <= Forbidden / 2)
            return [];

        var matches = new List<PrositeProfileMatch>();
        var barred = new bool[residues.Length];
        foreach (Hit hit in Scan(residues, bestOnly ? optimum : cutOff, bestOnly))
        {
            // For a single match the pftools report the optimal score of their first, score-only, pass.
            PrositeProfileMatch match =
                Report(sequence, residues, barred, bestOnly ? hit with { Score = optimum } : hit, normalization);
            if (match.End >= match.Start)
                matches.Add(match);
            for (int i = hit.FirstProtected; i <= hit.LastProtected; i++)
                barred[i] = true;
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

    // Node i (0 … L) of the path matrix is insert position i; match position i leads from node i − 1 to node i. In each row
    // (residues consumed so far) a node has one value per state that the path takes next: match, insertion or deletion.
    // Residue positions are 0-based here; "row r" stands after the first r residues.

    private const int Begin = 0, ToMatch = 0, ToInsert = 1, ToDeletion = 2, ToEnd = 3;
    private const int FromBegin = 0, FromMatch = 1, FromInsert = 2, FromDeletion = 3;

    /// <summary>Floor of the initiation and termination scores (pfsearch).</summary>
    private const int Floor = Forbidden / 4 * 3;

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

    // As pftools print a residue: a letter outside the alphabet is N for alphabets of fewer than 20 letters, else X.
    // A character that is no letter (pftools delete it) stays as the caller wrote it.
    private char Symbol(char written, int residue)
    {
        if (residue < Alphabet.Length)
            return Alphabet[residue];
        if (!char.IsAsciiLetter(written))
            return written;
        return Alphabet.Length < 20 ? 'N' : 'X';
    }

    private int Transition(int node, int from, int to) => _transitions[node * 16 + from * 4 + to];

    // Unless the profile is circular, an alignment cannot begin at or after N2 nor end before N1.
    private int ProtectedFirst => _unique ? 1 : _protectedFirst;

    private int ProtectedLast => _unique ? Length : _protectedLast;

    /// <summary>Initiation score of the paths that start in <paramref name="node"/> with a step to <paramref name="to"/>.</summary>
    private int BeginScore(int node, int to, bool atSequenceStart)
    {
        InsertScores insert = _inserts[node];
        int b = atSequenceStart ? insert.B0 : insert.B1;
        if (!IsCircular && node >= ProtectedLast)
            b = Forbidden;
        return Math.Max(Floor, b + Transition(node, FromBegin, to));
    }

    /// <summary>Termination score of the paths that leave <paramref name="node"/> from state <paramref name="from"/>.</summary>
    private int EndScore(int node, int from, bool atSequenceEnd)
    {
        InsertScores insert = _inserts[node];
        int e = atSequenceEnd ? insert.E0 : insert.E1;
        if (!IsCircular && node < ProtectedFirst)
            e = Forbidden;
        return Math.Max(Floor, e + Transition(node, from, ToEnd));
    }

    private int MatchScore(int node, int residue) => _matches[node - 1].Residues[residue];

    private int DeletionScore(int node) => _matches[node - 1].Deletion;

    /// <summary>Score of the best alignment, ignoring disjointness.</summary>
    private int OptimalScore(int[] residues)
    {
        int length = Length;
        var match = new int[length + 1];
        var insert = new int[length + 1];
        var deletion = new int[length + 1];
        InitialRow(match, insert, deletion, atSequenceStart: true);
        int best = Forbidden;

        // Per node the transitions into (match, insertion, deletion, end) from each state; a path does not begin and end at once.
        ReadOnlySpan<Vector128<int>> transitions = MemoryMarshal.Cast<int, Vector128<int>>(_transitions);
        var begins = new Vector128<int>[length + 1];
        for (int node = 0; node <= length; node++)
        {
            begins[node] = Vector128.Create(
                BeginScore(node, ToMatch, false), BeginScore(node, ToInsert, false), BeginScore(node, ToDeletion, false), Forbidden);
        }

        for (int row = 0; row < residues.Length; row++)
        {
            int residue = residues[row];
            bool last = row == residues.Length - 1;
            int previousMatch = Forbidden;
            for (int node = 0; node <= length; node++)
            {
                InsertScores scores = _inserts[node];
                int km = node == 0 ? Forbidden : previousMatch + MatchScore(node, residue);
                int ki = insert[node] + scores.Residues[residue];
                int kd = node == 0 ? Forbidden : deletion[node - 1] + DeletionScore(node);
                previousMatch = match[node];

                ReadOnlySpan<Vector128<int>> from = transitions.Slice(node * 4, 4);
                Vector128<int> next = Vector128.Max(
                    Vector128.Max(begins[node], Vector128.Create(km) + from[FromMatch]),
                    Vector128.Max(Vector128.Create(ki) + from[FromInsert], Vector128.Create(kd) + from[FromDeletion]));
                match[node] = next[ToMatch];
                insert[node] = next[ToInsert];
                deletion[node] = next[ToDeletion];
                if (IsCircular || node >= ProtectedFirst)
                    best = Math.Max(best, next[ToEnd] + (last ? scores.E0 : scores.E1));
            }

            if (!IsCircular)
                continue;

            match[0] = Math.Max(match[0], match[length]);
            insert[0] = Math.Max(insert[0], insert[length]);
            deletion[0] = Math.Max(deletion[0], deletion[length]);
            for (int node = 1; node <= length; node++)
            {
                int kd = deletion[node - 1] + DeletionScore(node);
                if (deletion[node] >= kd + Transition(node, FromDeletion, ToDeletion))
                    break;
                match[node] = Math.Max(match[node], kd + Transition(node, FromDeletion, ToMatch));
                insert[node] = Math.Max(insert[node], kd + Transition(node, FromDeletion, ToInsert));
                deletion[node] = kd + Transition(node, FromDeletion, ToDeletion);
                // At the last residue pfsearch adds the insert score of the 12th letter here instead of the termination score.
                int twelfthLetter = Alphabet.Length >= 12 ? _inserts[node].Residues[11] : 0;
                best = Math.Max(best, kd + (last ? twelfthLetter : EndScore(node, FromDeletion, false)));
            }
        }

        return best;
    }

    /// <summary>The row in which every path only begins (and may delete match positions).</summary>
    private void InitialRow(int[] match, int[] insert, int[] deletion, bool atSequenceStart)
    {
        for (int node = 0; node <= Length; node++)
        {
            int kd = node == 0 ? Forbidden : deletion[node - 1] + DeletionScore(node);
            match[node] = Math.Max(BeginScore(node, ToMatch, atSequenceStart), kd + Transition(node, FromDeletion, ToMatch));
            insert[node] = Math.Max(BeginScore(node, ToInsert, atSequenceStart), kd + Transition(node, FromDeletion, ToInsert));
            deletion[node] = Math.Max(BeginScore(node, ToDeletion, atSequenceStart), kd + Transition(node, FromDeletion, ToDeletion));
        }

        if (!IsCircular)
            return;

        match[0] = Math.Max(match[0], match[Length]);
        insert[0] = Math.Max(insert[0], insert[Length]);
        deletion[0] = Math.Max(deletion[0], deletion[Length]);
        for (int node = 1; node <= Length; node++)
        {
            int kd = deletion[node - 1] + DeletionScore(node);
            if (deletion[node] >= kd + Transition(node, FromDeletion, ToDeletion))
                break;
            match[node] = Math.Max(match[node], kd + Transition(node, FromDeletion, ToMatch));
            insert[node] = Math.Max(insert[node], kd + Transition(node, FromDeletion, ToInsert));
            deletion[node] = kd + Transition(node, FromDeletion, ToDeletion);
        }
    }

    /// <summary>
    /// The best path to a state: its score, the row in which it began, and the first and last residue it has on a protected
    /// position (<c>First</c> beyond the sequence and <c>Last</c> −1 when there is none yet).
    /// </summary>
    private readonly record struct Path(int Score, int Begin, int First, int Last);

    /// <summary>An accepted alignment: residues <c>Start</c> … <c>End</c>, and the residues it bars.</summary>
    private readonly record struct Hit(int Score, int Start, int End, int FirstProtected, int LastProtected);

    /// <summary>Accepts alignments from left to right, as the pftools do (see <see cref="FindMatches"/>).</summary>
    private IEnumerable<Hit> Scan(int[] residues, int cutOff, bool bestOnly)
    {
        int length = Length, n = residues.Length, none = n;
        int first = ProtectedFirst, last = ProtectedLast;
        var barred = new bool[n];
        var match = new Path[length + 1];
        var insert = new Path[length + 1];
        var deletion = new Path[length + 1];
        var scores = (Match: new int[length + 1], Insert: new int[length + 1], Deletion: new int[length + 1]);
        int restart = 0;
        int checkSpacing = length / 2;
        Hit previous = default;

        while (true)
        {
            // (Re)start: all paths begin in row "restart".
            InitialRow(scores.Match, scores.Insert, scores.Deletion, atSequenceStart: restart == 0);
            for (int node = 0; node <= length; node++)
            {
                var fresh = new Path(0, restart, none, -1);
                var inside = new Path(0, restart, restart, restart);
                bool protects = node >= first && node < last;
                match[node] = (protects || node == first - 1 ? inside : fresh) with { Score = scores.Match[node] };
                insert[node] = (protects ? inside : fresh) with { Score = scores.Insert[node] };
                deletion[node] = fresh with { Score = scores.Deletion[node] };
            }

            var best = new Hit(Forbidden, 0, 0, 0, 0);
            int checkedRow = restart, restartCandidate = restart, nextCheck = restart + checkSpacing;
            bool accepted = false;

            for (int row = restart; row < n && !accepted; row++)
            {
                int residue = residues[row];
                int next = row + 1;
                if (barred[row])
                {
                    for (int node = first - 1; node < last; node++)
                    {
                        match[node] = match[node] with { Score = Forbidden };
                        if (node >= first)
                            insert[node] = insert[node] with { Score = Forbidden };
                    }
                }

                FillRow(row, residue, ref best);

                // The paths that stand before a protected step take residue "next" on a protected position.
                match[first - 1] = Enter(match[first - 1], next);
                for (int node = first; node < last; node++)
                {
                    match[node] = Enter(match[node], next);
                    insert[node] = Enter(insert[node], next);
                }

                if (best.Score >= cutOff)
                {
                    accepted = next == n || EarliestProtected(first, next) > best.LastProtected + 1;
                }
                else if (next >= nextCheck)
                {
                    if (EarliestProtected(first + 1, next) >= checkedRow)
                    {
                        restart = restartCandidate;
                        restartCandidate = EarliestBegin();
                        checkedRow = next;
                    }

                    nextCheck += checkSpacing;
                }
            }

            if (!accepted)
                yield break;

            // No residue on a protected position: pftools stop with "Illegal alignment". The match is reported, and the
            // search ends, as it would be found again for ever.
            if (best.LastProtected < best.FirstProtected)
            {
                yield return best;
                yield break;
            }

            bool barsMore = false;
            for (int i = best.FirstProtected; i <= best.LastProtected; i++)
            {
                barsMore |= !barred[i];
                barred[i] = true;
            }

            // A repeat of the previous hit that bars nothing new would be found for ever.
            if (!barsMore && best == previous)
                yield break;

            previous = best;
            yield return best;
            if (bestOnly)
                yield break;
        }

        Path Enter(Path path, int row) => path with { First = Math.Min(path.First, row), Last = row };

        // The first protected residue of any live path, counted from 1 and at most "row" (the last residue consumed).
        int EarliestProtected(int from, int row)
        {
            int earliest = row;
            for (int node = from; node <= length; node++)
                earliest = Math.Min(earliest, Math.Min(match[node].First, Math.Min(insert[node].First, deletion[node].First)) + 1);
            return earliest;
        }

        int EarliestBegin()
        {
            int earliest = match[length].Begin;
            for (int node = 0; node <= length; node++)
                earliest = Math.Min(earliest, Math.Min(match[node].Begin, Math.Min(insert[node].Begin, deletion[node].Begin)));
            return earliest;
        }

        void FillRow(int row, int residue, ref Hit best)
        {
            int next = row + 1;
            bool atEnd = next == n;
            var begun = new Path(0, next, none, -1);
            Path previousMatch = default;
            for (int node = 0; node <= length; node++)
            {
                // Arrivals in this node: through match and insertion with the residue, through deletion without.
                Path viaMatch = node == 0
                    ? begun with { Score = Forbidden }
                    : previousMatch with { Score = previousMatch.Score + MatchScore(node, residue) };
                Path viaInsert = insert[node] with { Score = insert[node].Score + _inserts[node].Residues[residue] };
                Path viaDeletion = node == 0
                    ? begun with { Score = Forbidden }
                    : deletion[node - 1] with { Score = deletion[node - 1].Score + DeletionScore(node) };
                previousMatch = match[node];

                int endMatch = node == 0 ? Forbidden : viaMatch.Score + EndScore(node, FromMatch, atEnd);
                int endInsert = node == 0 ? Forbidden : viaInsert.Score + EndScore(node, FromInsert, atEnd);
                int endDeletion = node == 0 ? Forbidden : viaDeletion.Score + EndScore(node, FromDeletion, atEnd);
                int end = Math.Max(endDeletion, Math.Max(endMatch, endInsert));
                if (end > best.Score)
                {
                    Path ending = end == endMatch ? viaMatch : viaInsert;
                    best = ToHit(end == endDeletion ? viaDeletion : ending, end, row);
                }

                match[node] = Choose(node, ToMatch, begun, viaMatch, viaInsert, viaDeletion);
                deletion[node] = Choose(node, ToDeletion, begun, viaMatch, viaInsert, viaDeletion);
                Path inserted = Choose(node, ToInsert, begun, viaMatch, viaInsert, viaDeletion, out bool fromDeletion);
                // pfsearch takes the last protected residue of an insertion after a deletion from two nodes back.
                insert[node] = fromDeletion && node >= 2 ? inserted with { Last = deletion[node - 2].Last } : inserted;
            }

            if (!IsCircular)
                return;

            if (match[length].Score > match[0].Score)
                match[0] = match[length];
            if (insert[length].Score > insert[0].Score)
                insert[0] = insert[length];
            if (deletion[length].Score > deletion[0].Score)
                deletion[0] = deletion[length];

            // Deletions that run over the end of the profile.
            for (int node = 1; node <= length; node++)
            {
                Path origin = deletion[node - 1];
                int kd = origin.Score + DeletionScore(node);
                if (deletion[node].Score >= kd + Transition(node, FromDeletion, ToDeletion))
                    break;
                int toMatch = kd + Transition(node, FromDeletion, ToMatch);
                if (toMatch > match[node].Score)
                    match[node] = origin with { Score = toMatch };
                int toInsert = kd + Transition(node, FromDeletion, ToInsert);
                if (toInsert > insert[node].Score)
                    insert[node] = origin with { Score = toInsert };
                deletion[node] = origin with { Score = kd + Transition(node, FromDeletion, ToDeletion) };
                int end = kd + EndScore(node, FromDeletion, atEnd);
                // As in pftools, a maximum found here keeps the end row of the maximum before it.
                if (end > best.Score)
                    best = ToHit(origin, end, row) with { End = best.Score > Forbidden ? best.End : row };
            }
        }

        Hit ToHit(Path path, int score, int row) =>
            new(score, path.Begin, row, path.First, path.Last < 0 ? row : path.Last);
    }

    private Path Choose(int node, int to, Path begun, Path viaMatch, Path viaInsert, Path viaDeletion) =>
        Choose(node, to, begun, viaMatch, viaInsert, viaDeletion, out _);

    /// <summary>The best path into state <paramref name="to"/>; of equally good ones begin, deletion, match, insertion.</summary>
    private Path Choose(int node, int to, Path begun, Path viaMatch, Path viaInsert, Path viaDeletion, out bool fromDeletion)
    {
        Path chosen = begun with { Score = BeginScore(node, to, false) };
        fromDeletion = false;
        int score = viaDeletion.Score + Transition(node, FromDeletion, to);
        if (score > chosen.Score)
        {
            chosen = viaDeletion with { Score = score };
            fromDeletion = true;
        }

        score = viaMatch.Score + Transition(node, FromMatch, to);
        if (score > chosen.Score)
        {
            chosen = viaMatch with { Score = score };
            fromDeletion = false;
        }

        score = viaInsert.Score + Transition(node, FromInsert, to);
        if (score > chosen.Score)
        {
            chosen = viaInsert with { Score = score };
            fromDeletion = false;
        }

        return chosen;
    }

    /// <summary>
    /// Reconstructs the alignment of an accepted hit: the path matrix of the residues <c>Start</c> … <c>End</c>, with the
    /// residues of the earlier hits barred; it is traced back from the first node whose termination reaches the score.
    /// Of equally good sources of a state: begin, insertion, match, deletion.
    /// </summary>
    private PrositeProfileMatch Report(
        string sequence, int[] residues, bool[] barred, Hit hit, PrositeProfileNormalization? normalization)
    {
        int length = Length, width = length + 1;
        int rows = hit.End - hit.Start + 2;
        // Two bits per target state (match, insertion, deletion): the state the path came from.
        var trace = new byte[rows * width];
        var match = new int[width];
        var insert = new int[width];
        var deletion = new int[width];
        int endNode = -1, endState = Begin, endPosition = 0;

        for (int r = 0; r < rows; r++)
        {
            int row = hit.Start + r - 1; // the residue consumed in this row
            bool initial = r == 0, final = r == rows - 1;
            bool atStart = initial && hit.Start == 0;
            bool atEnd = final && hit.End == residues.Length - 1;
            int residue = initial ? 0 : residues[row];
            if (!initial && barred[row])
            {
                for (int node = ProtectedFirst - 1; node < ProtectedLast; node++)
                {
                    match[node] = Forbidden;
                    if (node >= ProtectedFirst)
                        insert[node] = Forbidden;
                }
            }

            int previousMatch = Forbidden;
            for (int node = 0; node <= length; node++)
            {
                int km = initial || node == 0 ? Forbidden : previousMatch + MatchScore(node, residue);
                int ki = initial ? Forbidden : insert[node] + _inserts[node].Residues[residue];
                int kd = node == 0 ? Forbidden : deletion[node - 1] + DeletionScore(node);
                previousMatch = match[node];
                match[node] = Source(node, ToMatch, atStart, km, ki, kd, out int matchSource);
                insert[node] = Source(node, ToInsert, atStart, km, ki, kd, out int insertSource);
                deletion[node] = Source(node, ToDeletion, atStart, km, ki, kd, out int deletionSource);
                trace[r * width + node] = (byte)(matchSource | insertSource << 2 | deletionSource << 4);

                if (final && endNode < 0)
                {
                    if (ki + EndScore(node, FromInsert, atEnd) >= hit.Score)
                        (endNode, endState, endPosition) = (node, FromInsert, node);
                    else if (node > 0 && km + EndScore(node, FromMatch, atEnd) >= hit.Score)
                        (endNode, endState, endPosition) = (node, FromMatch, node);
                    else if (node > 0 && kd + EndScore(node, FromDeletion, atEnd) >= hit.Score)
                        (endNode, endState, endPosition) = (node, FromDeletion, node);
                }
            }

            if (!IsCircular || (final && endNode >= 0))
                continue;

            int offset = r * width;
            Merge(match, 0);
            Merge(insert, 2);
            Merge(deletion, 4);
            int exit = 1;
            for (; exit <= length; exit++)
            {
                int node = exit;
                int kd = deletion[node - 1] + DeletionScore(node);
                // An alignment that ends behind the end of the profile: pfsearch takes the last node that reaches the
                // score, but counts the profile position from the node at which this loop stops.
                if (final && kd + EndScore(node, FromDeletion, atEnd) >= hit.Score)
                    (endNode, endState) = (node, FromDeletion);
                if (deletion[node] >= kd + Transition(node, FromDeletion, ToDeletion))
                    break;
                Wrap(match, node, ToMatch, 0, kd);
                Wrap(insert, node, ToInsert, 2, kd);
                deletion[node] = kd + Transition(node, FromDeletion, ToDeletion);
                SetSource(offset + node, 4, FromDeletion);
            }

            if (final)
                endPosition = exit;

            // Node 0 is node L of the previous turn of the profile.
            void Merge(int[] state, int shift)
            {
                if (state[0] >= state[length])
                    return;
                state[0] = state[length];
                SetSource(offset, shift, trace[offset + length] >> shift & 3);
            }

            void Wrap(int[] state, int node, int to, int shift, int kd)
            {
                int score = kd + Transition(node, FromDeletion, to);
                if (score <= state[node])
                    return;
                state[node] = score;
                SetSource(offset + node, shift, FromDeletion);
            }
        }

        // pftools follow the cell of the path matrix and the profile position separately; they differ only after an end behind
        // the end of a circular profile (see above). Where that leads out of the matrix (pftools crash), the node is used.
        int endCell = (rows - 1) * width + Math.Max(endNode, 0);
        (List<char> symbols, int position, bool complete) = TraceBack(endPosition);
        int profileEnd = endPosition;
        if (!complete)
        {
            profileEnd = Math.Max(endNode, 0);
            (symbols, position, _) = TraceBack(profileEnd);
        }

        if (position >= length)
            position = 0;
        symbols.Reverse();

        double? normalized = normalization?.Normalize(hit.Score, sequence.Length);
        PrositeProfileCutOff? level = LevelReached(hit.Score, normalization, normalized);
        return new PrositeProfileMatch(
            hit.Start, hit.End, position + 1, profileEnd, hit.Score, normalized, level?.Level, level?.Text ?? "",
            string.Concat(new string('-', Math.Max(position, 0)), new string([.. symbols]), new string('-', Math.Max(length - profileEnd, 0))));

        void SetSource(int cell, int shift, int source) => trace[cell] = (byte)(trace[cell] & ~(3 << shift) | source << shift);

        (List<char> Symbols, int Position, bool Complete) TraceBack(int position)
        {
            var symbols = new List<char>();
            int cell = endCell, consumed = hit.End, state = endState;
            while (state != Begin)
            {
                int shift;
                if (state == FromInsert)
                {
                    symbols.Add(SequenceCase.ToLowerAscii(Symbol(sequence[consumed], residues[consumed--])));
                    cell -= width;
                    shift = 2;
                }
                else
                {
                    if (state == FromMatch)
                    {
                        symbols.Add(Symbol(sequence[consumed], residues[consumed--]));
                        cell -= width + 1;
                        shift = 0;
                    }
                    else
                    {
                        symbols.Add('-');
                        cell--;
                        shift = 4;
                    }

                    position--;
                    if (IsCircular && position == 0)
                    {
                        position = length;
                        cell += length;
                    }
                }

                if (cell >= trace.Length || symbols.Count > trace.Length)
                    return (symbols, position, false);
                // Before the matrix pftools read a zero: the alignment begins there.
                state = cell < 0 ? Begin : trace[cell] >> shift & 3;
                if (state is FromMatch or FromInsert && consumed < 0)
                    return (symbols, position, false);
            }

            return (symbols, position, true);
        }
    }

    private int Source(int node, int to, bool atSequenceStart, int km, int ki, int kd, out int source)
    {
        int best = BeginScore(node, to, atSequenceStart);
        source = Begin;
        int score = ki + Transition(node, FromInsert, to);
        if (score > best)
            (best, source) = (score, FromInsert);
        score = km + Transition(node, FromMatch, to);
        if (score > best)
            (best, source) = (score, FromMatch);
        score = kd + Transition(node, FromDeletion, to);
        if (score > best)
            (best, source) = (score, FromDeletion);
        return best;
    }

    #endregion
}
