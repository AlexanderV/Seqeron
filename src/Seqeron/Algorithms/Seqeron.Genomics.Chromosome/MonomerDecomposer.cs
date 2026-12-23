using System.Numerics;

namespace Seqeron.Genomics.Chromosome;

/// <summary>
/// Solves the String Decomposition Problem (Dvorkina T, Bzikadze AV, Pevzner PA (2020), Bioinformatics
/// 36(Suppl_1):i93-i101, doi:10.1093/bioinformatics/btaa454): the concatenation of monomer copies, on either strand,
/// that has the best global alignment to the sequence (match +1, mismatch, insertion and deletion −1).
/// </summary>
/// <remarks>
/// Independent implementation of the published problem, exact over the whole sequence: each cell carries the start of its
/// block, so one row of cells and one block per sequence position are enough to trace the optimum back. N never matches,
/// so an assembly gap is not read as a repeat.
/// </remarks>
internal static class MonomerDecomposer
{
    /// <summary>One block: monomer index, strand and 0-based half-open coordinates.</summary>
    internal readonly record struct Block(int Monomer, bool IsReverseStrand, int Start, int End);

    /// <summary>Decomposes an upper-case sequence into copies of upper-case, non-empty monomers.</summary>
    internal static List<Block> Decompose(string sequence, IReadOnlyList<string> monomers)
    {
        var strands = monomers.Concat(monomers.Select(DnaSequence.GetReverseComplementString)).ToArray();
        var rows = new MonomerRows(strands);
        var profiles = new Dictionary<char, Vector<int>[]>();

        // closing[i]: the last block of the best decomposition of the first i bases.
        var closing = new (int Strand, int Start)[sequence.Length + 1];
        for (int end = 1; end <= sequence.Length; end++)
        {
            char symbol = sequence[end - 1];
            if (!profiles.TryGetValue(symbol, out var profile))
                profiles[symbol] = profile = rows.CreateProfile(symbol);

            rows.AlignBase(profile);
            int best = int.MinValue;
            for (int s = 0; s < strands.Length; s++)
            {
                var (score, start) = rows.Complete(s);
                if (score > best)
                {
                    best = score;
                    closing[end] = (s, start);
                }
            }

            rows.OpenBlock(best, end);
        }

        var blocks = new List<Block>();
        for (int end = sequence.Length; end > 0; end = closing[end].Start)
        {
            var (strand, start) = closing[end];
            blocks.Add(new Block(strand % monomers.Count, strand >= monomers.Count, start, end));
        }

        blocks.Reverse();
        return blocks;
    }

    /// <summary>
    /// The current row of every monomer: column c holds the best score with c of its bases consumed and where that block
    /// started. Monomers are independent within a row, so each vector lane is one monomer.
    /// </summary>
    private sealed class MonomerRows
    {
        private readonly string[] _monomers;
        private readonly int _columns;
        private readonly int _groups;
        private readonly Vector<int>[] _scores;
        private readonly Vector<int>[] _starts;

        internal MonomerRows(string[] monomers)
        {
            _monomers = monomers;
            _columns = monomers.Max(m => m.Length) + 1;
            _groups = (monomers.Length + Vector<int>.Count - 1) / Vector<int>.Count;
            _scores = new Vector<int>[_groups * _columns];
            _starts = new Vector<int>[_groups * _columns];

            // Before the first base of the sequence only deletions are possible.
            for (int i = 0; i < _scores.Length; i++)
                _scores[i] = new Vector<int>(-(i % _columns));
        }

        /// <summary>Match (+1) or mismatch (−1) of a symbol against every monomer base.</summary>
        internal Vector<int>[] CreateProfile(char symbol)
        {
            var profile = new Vector<int>[_scores.Length];
            Array.Fill(profile, new Vector<int>(-1));
            if (symbol == 'N')
                return profile;

            for (int s = 0; s < _monomers.Length; s++)
            {
                for (int c = 1; c <= _monomers[s].Length; c++)
                {
                    if (_monomers[s][c - 1] == symbol)
                    {
                        ref var cell = ref profile[Cell(s, c)];
                        cell = cell.WithElement(s % Vector<int>.Count, 1);
                    }
                }
            }

            return profile;
        }

        /// <summary>Advances all rows by one sequence base (global alignment recurrence).</summary>
        internal void AlignBase(Vector<int>[] profile)
        {
            for (int group = 0; group < _groups; group++)
            {
                int first = group * _columns;
                var scores = _scores.AsSpan(first, _columns);
                var starts = _starts.AsSpan(first, _columns);
                var symbolScores = profile.AsSpan(first, _columns);

                Vector<int> diagonal = scores[0], diagonalStart = starts[0];
                var left = diagonal - Vector<int>.One; // base skipped before the first base of the monomer
                var leftStart = diagonalStart;
                scores[0] = left;
                for (int c = 1; c < scores.Length; c++)
                {
                    Vector<int> above = scores[c], aboveStart = starts[c];
                    var value = diagonal + symbolScores[c];
                    var start = diagonalStart;

                    var insertion = above - Vector<int>.One;
                    var better = Vector.GreaterThan(insertion, value);
                    value = Vector.ConditionalSelect(better, insertion, value);
                    start = Vector.ConditionalSelect(better, aboveStart, start);

                    var deletion = left - Vector<int>.One;
                    better = Vector.GreaterThan(deletion, value);
                    left = Vector.ConditionalSelect(better, deletion, value);
                    leftStart = Vector.ConditionalSelect(better, leftStart, start);

                    scores[c] = left;
                    starts[c] = leftStart;
                    diagonal = above;
                    diagonalStart = aboveStart;
                }
            }
        }

        /// <summary>Score and block start with all bases of a monomer consumed.</summary>
        internal (int Score, int Start) Complete(int monomer)
        {
            int cell = Cell(monomer, _monomers[monomer].Length), lane = monomer % Vector<int>.Count;
            return (_scores[cell][lane], _starts[cell][lane]);
        }

        /// <summary>Lets a new block start at <paramref name="position"/>, possibly with its first bases deleted.</summary>
        internal void OpenBlock(int best, int position)
        {
            var newStart = new Vector<int>(position);
            for (int group = 0; group < _groups; group++)
            {
                for (int c = 0; c < _columns; c++)
                {
                    ref var score = ref _scores[group * _columns + c];
                    var opened = new Vector<int>(best - c);
                    var better = Vector.GreaterThan(opened, score);

                    // Scores fall by at most 1 per column: once a column is not improved, no later one is.
                    if (better == Vector<int>.Zero)
                        break;

                    score = Vector.ConditionalSelect(better, opened, score);
                    ref var start = ref _starts[group * _columns + c];
                    start = Vector.ConditionalSelect(better, newStart, start);
                }
            }
        }

        private int Cell(int monomer, int column) => monomer / Vector<int>.Count * _columns + column;
    }
}
