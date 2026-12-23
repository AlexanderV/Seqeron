using System.Numerics;
using System.Runtime.InteropServices;

namespace Seqeron.Genomics.Chromosome;

/// <summary>
/// Solves the String Decomposition Problem (Dvorkina T, Bzikadze AV, Pevzner PA (2020), Bioinformatics
/// 36(Suppl_1):i93-i101, doi:10.1093/bioinformatics/btaa454): the concatenation of monomer copies, on either strand,
/// that has the best global alignment to the sequence (match +1, mismatch, insertion and deletion −1).
/// </summary>
/// <remarks>
/// Independent implementation of the published problem, exact over the whole sequence. The forward pass keeps one row of
/// scores and records the best score and the last monomer of every prefix; the start of a block is found by aligning that
/// monomer again. N never matches, so an assembly gap is not read as a repeat.
/// </remarks>
internal static class MonomerDecomposer
{
    /// <summary>One block: monomer index, strand and 0-based half-open coordinates.</summary>
    internal readonly record struct Block(int Monomer, bool IsReverseStrand, int Start, int End);

    /// <summary>Longest monomer whose column scores fit the 16-bit lanes (see <c>MonomerRows.MaxOffset</c>).</summary>
    internal const int MaxMonomerLength = 16_000;

    /// <summary>Decomposes an upper-case sequence into copies of upper-case, non-empty monomers.</summary>
    internal static List<Block> Decompose(string sequence, IReadOnlyList<string> monomers)
    {
        var strands = monomers.Concat(monomers.Select(DnaSequence.GetReverseComplementString)).ToArray();
        var rows = new MonomerRows(strands);

        // Score and last monomer of the best decomposition of every prefix.
        var best = new int[sequence.Length + 1];
        var last = new int[sequence.Length + 1];
        for (int end = 1; end <= sequence.Length; end++)
            (best[end], last[end]) = rows.AddBase(sequence[end - 1]);

        var blocks = new List<Block>();
        for (int end = sequence.Length, start; end > 0; end = start)
        {
            int strand = last[end];
            start = FindBlockStart(sequence, best, strands[strand], end);
            blocks.Add(new Block(strand % monomers.Count, strand >= monomers.Count, start, end));
        }

        blocks.Reverse();
        return blocks;
    }

    /// <summary>Start of the copy of <paramref name="monomer"/> that ends the best decomposition of the prefix.</summary>
    private static int FindBlockStart(string sequence, int[] best, string monomer, int end)
    {
        var scores = new int[monomer.Length + 1];
        var starts = new int[monomer.Length + 1];
        long window = monomer.Length;
        while (true)
        {
            window *= 2;
            int from = (int)Math.Max(0, end - window);
            Array.Fill(scores, int.MinValue / 2);
            OpenBlock(from);
            for (int position = from; position < end; position++)
            {
                if (position > from)
                    OpenBlock(position);

                char symbol = sequence[position];
                int diagonal = scores[0], diagonalStart = starts[0];
                scores[0]--;
                for (int c = 1; c < scores.Length; c++)
                {
                    int above = scores[c], aboveStart = starts[c];
                    int score = diagonal + (symbol == monomer[c - 1] && symbol != 'N' ? 1 : -1), start = diagonalStart;
                    if (above - 1 > score)
                        (score, start) = (above - 1, aboveStart);
                    if (scores[c - 1] - 1 > score)
                        (score, start) = (scores[c - 1] - 1, starts[c - 1]);
                    (scores[c], starts[c]) = (score, start);
                    (diagonal, diagonalStart) = (above, aboveStart);
                }
            }

            if (scores[^1] == best[end])
                return starts[^1];
        }

        void OpenBlock(int position)
        {
            for (int c = 0; c < scores.Length && best[position] - c > scores[c]; c++)
                (scores[c], starts[c]) = (best[position] - c, position);
        }
    }

    /// <summary>
    /// The current row of every monomer: column c holds the best score with c of its bases consumed. Monomers are independent
    /// within a row, so each vector lane is one monomer; monomers of similar length share a vector.
    /// </summary>
    private sealed class MonomerRows
    {
        /// <summary>Scores of a row differ from the best one by at most the monomer length; they are moved back to 0 before they
        /// can overflow.</summary>
        private const int MaxOffset = short.MaxValue / 2;

        private readonly string[] _monomers;
        private readonly Vector<short>[] _scores;
        private readonly (int First, int Columns)[] _groups;

        /// <summary>First lane-sized cell of each monomer; column c is c vectors further.</summary>
        private readonly int[] _firstCell;
        private readonly int[] _lastCell;
        private readonly Dictionary<char, Vector<short>[]> _profiles = [];

        /// <summary>True score of a stored 0.</summary>
        private int _base;

        internal MonomerRows(string[] monomers)
        {
            _monomers = monomers;
            _firstCell = new int[monomers.Length];
            _lastCell = new int[monomers.Length];
            _groups = new (int, int)[(monomers.Length + Vector<short>.Count - 1) / Vector<short>.Count];

            int cells = 0, group = 0;
            foreach (int[] members in Enumerable.Range(0, monomers.Length).OrderBy(m => monomers[m].Length).Chunk(Vector<short>.Count))
            {
                int columns = monomers[members[^1]].Length + 1;
                for (int lane = 0; lane < members.Length; lane++)
                {
                    _firstCell[members[lane]] = cells * Vector<short>.Count + lane;
                    _lastCell[members[lane]] = (cells + monomers[members[lane]].Length) * Vector<short>.Count + lane;
                }

                _groups[group++] = (cells, columns);
                cells += columns;
            }

            // Before the first base of the sequence only deletions are possible.
            _scores = new Vector<short>[cells];
            foreach (var (first, columns) in _groups)
            {
                for (int c = 0; c < columns; c++)
                    _scores[first + c] = new Vector<short>((short)-c);
            }
        }

        /// <summary>Advances all rows by one base and lets a new block start after it.</summary>
        /// <returns>The best score of a decomposition that ends here, and its last monomer.</returns>
        internal (int Score, int Monomer) AddBase(char symbol)
        {
            if (!_profiles.TryGetValue(symbol, out var profile))
                _profiles[symbol] = profile = CreateProfile(symbol);
            foreach (var (first, columns) in _groups)
                AlignBase(_scores.AsSpan(first, columns), profile.AsSpan(first, columns));

            var cells = MemoryMarshal.Cast<Vector<short>, short>(_scores.AsSpan());
            int best = short.MinValue, monomer = 0;
            for (int m = 0; m < _lastCell.Length; m++)
            {
                if (cells[_lastCell[m]] > best)
                    (best, monomer) = (cells[_lastCell[m]], m);
            }

            foreach (var (first, columns) in _groups)
                OpenBlock(_scores.AsSpan(first, columns), best);

            int score = _base + best;
            if (Math.Abs(best) > MaxOffset)
            {
                var offset = new Vector<short>((short)best);
                foreach (ref var cell in _scores.AsSpan())
                    cell -= offset;
                _base = score;
            }

            return (score, monomer);
        }

        /// <summary>Match (+1) or mismatch (−1) of a symbol against every monomer base.</summary>
        private Vector<short>[] CreateProfile(char symbol)
        {
            var profile = new Vector<short>[_scores.Length];
            var cells = MemoryMarshal.Cast<Vector<short>, short>(profile.AsSpan());
            cells.Fill(-1);
            for (int m = 0; m < _monomers.Length && symbol != 'N'; m++)
            {
                for (int c = 1; c <= _monomers[m].Length; c++)
                {
                    if (_monomers[m][c - 1] == symbol)
                        cells[_firstCell[m] + c * Vector<short>.Count] = 1;
                }
            }

            return profile;
        }

        /// <summary>Global alignment recurrence for one sequence base.</summary>
        private static void AlignBase(Span<Vector<short>> scores, ReadOnlySpan<Vector<short>> symbolScores)
        {
            var diagonal = scores[0];
            var left = diagonal - Vector<short>.One; // base skipped before the first base of the monomer
            scores[0] = left;
            for (int c = 1; c < scores.Length; c++)
            {
                var above = scores[c];
                left = Vector.Max(
                    Vector.Max(diagonal + symbolScores[c], above - Vector<short>.One),
                    left - Vector<short>.One);
                scores[c] = left;
                diagonal = above;
            }
        }

        /// <summary>Lets a new block start with score <paramref name="best"/>, possibly with its first bases deleted.</summary>
        private static void OpenBlock(Span<Vector<short>> scores, int best)
        {
            for (int c = 0; c < scores.Length; c++)
            {
                var opened = new Vector<short>((short)(best - c));

                // Scores fall by at most 1 per column: once a column is not improved, no later one is.
                if (!Vector.GreaterThanAny(opened, scores[c]))
                    break;
                scores[c] = Vector.Max(scores[c], opened);
            }
        }
    }
}
