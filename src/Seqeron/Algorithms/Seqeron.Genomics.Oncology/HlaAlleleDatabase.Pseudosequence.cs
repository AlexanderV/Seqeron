using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Oncology;

// MHC pseudosequence derivation hook (unit HLA-DB-001). Research-grade, alpha, not for clinical or diagnostic use.
public sealed partial class HlaAlleleDatabase
{
    private const int DefaultSignalPeptideLength = 24;
    private const int GapOpenPenalty = 10;
    private const int GapExtendPenalty = 1;
    private const int NegativeInfinity = int.MinValue / 4;

    private static readonly int[] PositionTable =
    [
        7, 9, 24, 45, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84, 91, 95, 97, 99, 102, 114, 116, 118,
        143, 147, 150, 152, 156, 158, 159, 163, 167, 171, 199,
    ];

    /// <summary>
    /// The 37 positions (1-based, numbered along the mature HLA-A*02:01 chain, i.e. after its 24-residue signal peptide) whose
    /// residues form the 37-residue MHC class I pseudosequence of the MHCflurry 2020 pan-allele release. They are the 34
    /// contact positions of the NetMHCpan pseudosequence (the MHCflurry 2.x documentation lists 7, 9, 24, 45, 59, ... 171) plus the
    /// three disambiguation positions 91, 102 and 199 of the older 37-residue table (derived and checked against 11 141 of 11 594
    /// class I alleles in the HLA-DB-001 Evidence). Ascending.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public static IReadOnlyList<int> PseudosequencePositions37 { get; } = Array.AsReadOnly(PositionTable);

    /// <summary>
    /// Derives a pseudosequence of an MHC class I protein: the residue of <paramref name="protein"/> that is aligned to each
    /// mature position of <paramref name="referenceProtein"/> (<c>X</c> where the position falls in a gap or beyond the end of
    /// <paramref name="protein"/>). Positions are alignment columns, not string indexes: the two precursor sequences are aligned
    /// globally with BLOSUM62, a gap of length k costing 10 + (k − 1) and end gaps free (the model of the Biopython
    /// <c>PairwiseAligner</c> with open −10, extend −1, end gaps 0), so insertions and deletions shift the mapping correctly.
    /// ASSUMPTION A3: this is an alignment to a single A*02:01 reference, not the clustal multiple alignment MHCflurry used; it
    /// reproduces the bundled table on 11 141 of 11 594 real class I alleles, the rest differing only at <c>X</c> or at partial
    /// protein edges.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="protein">The precursor protein (signal peptide included) of the allele.</param>
    /// <param name="referenceProtein">The precursor protein of the reference allele (HLA-A*02:01).</param>
    /// <param name="referenceSignalLength">The length of the reference's signal peptide (24 for HLA-A*02:01).</param>
    /// <param name="positions">The mature reference positions to read; null for <see cref="PseudosequencePositions37"/>.</param>
    /// <returns>One character per position.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="protein"/> or <paramref name="referenceProtein"/> is null.</exception>
    /// <exception cref="ArgumentException">A sequence is empty, <paramref name="positions"/> is empty, or the reference is shorter than
    /// the signal peptide plus the largest position.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="referenceSignalLength"/> is negative or a position is below 1.</exception>
    public static string DerivePseudosequence(
        string protein,
        string referenceProtein,
        int referenceSignalLength = DefaultSignalPeptideLength,
        IReadOnlyList<int>? positions = null)
    {
        ArgumentNullException.ThrowIfNull(protein);
        ArgumentNullException.ThrowIfNull(referenceProtein);
        if (protein.Length == 0 || referenceProtein.Length == 0)
        {
            throw new ArgumentException("Protein sequences must not be empty.", protein.Length == 0 ? nameof(protein) : nameof(referenceProtein));
        }

        ArgumentOutOfRangeException.ThrowIfNegative(referenceSignalLength);
        IReadOnlyList<int> wanted = positions ?? PseudosequencePositions37;
        if (wanted.Count == 0)
        {
            throw new ArgumentException("At least one position is required.", nameof(positions));
        }

        if (wanted.Any(p => p < 1))
        {
            throw new ArgumentOutOfRangeException(nameof(positions), "Positions are 1-based.");
        }

        int needed = referenceSignalLength + wanted.Max();
        if (referenceProtein.Length < needed)
        {
            throw new ArgumentException(
                $"The reference has {referenceProtein.Length} residues but signal peptide {referenceSignalLength} + position {wanted.Max()} needs {needed}.",
                nameof(referenceProtein));
        }

        string query = protein.ToUpperInvariant();
        int[] queryOf = MapReferenceToQuery(referenceProtein.ToUpperInvariant(), query);
        char[] result = new char[wanted.Count];
        for (int k = 0; k < result.Length; k++)
        {
            int q = queryOf[referenceSignalLength + wanted[k] - 1];
            result[k] = q >= 0 ? query[q] : 'X';
        }

        return new string(result);
    }

    // Affine-gap (Gotoh) global alignment with free end gaps; returns, for every reference residue, the index of the
    // aligned query residue or -1. States: M = reference i with query j, X = reference i against a gap, Y = query j against a gap.
    private static int[] MapReferenceToQuery(string reference, string query)
    {
        int n = reference.Length;
        int m = query.Length;
        int width = m + 1;
        int[] mat = new int[(n + 1) * width];
        int[] gapRef = new int[(n + 1) * width];
        int[] gapQuery = new int[(n + 1) * width];
        InitialiseBorders(n, m, width, mat, gapRef, gapQuery);

        for (int i = 1; i <= n; i++)
        {
            for (int j = 1; j <= m; j++)
            {
                int at = (i * width) + j;
                int diagonal = (((i - 1) * width) + j) - 1;
                mat[at] = Math.Max(mat[diagonal], Math.Max(gapRef[diagonal], gapQuery[diagonal])) + ProteinAligner.Score(reference[i - 1], query[j - 1]);
                int up = ((i - 1) * width) + j;
                gapRef[at] = Math.Max(Math.Max(mat[up], gapQuery[up]) - GapOpenPenalty, gapRef[up] - GapExtendPenalty);
                int left = at - 1;
                gapQuery[at] = Math.Max(Math.Max(mat[left], gapRef[left]) - GapOpenPenalty, gapQuery[left] - GapExtendPenalty);
            }
        }

        (int endI, int endJ) = BestEnd(n, m, width, mat);
        return Traceback(reference.Length, width, endI, endJ, mat, gapRef, gapQuery, reference, query);
    }

    private static void InitialiseBorders(int n, int m, int width, int[] mat, int[] gapRef, int[] gapQuery)
    {
        Array.Fill(mat, NegativeInfinity);
        Array.Fill(gapRef, NegativeInfinity);
        Array.Fill(gapQuery, NegativeInfinity);
        mat[0] = 0;
        for (int i = 1; i <= n; i++)
        {
            gapRef[i * width] = 0; // reference prefix before the query starts: free end gap
        }

        for (int j = 1; j <= m; j++)
        {
            gapQuery[j] = 0; // query prefix before the reference starts: free end gap
        }
    }

    // Free trailing gaps: the alignment may end anywhere on the last row or the last column.
    private static (int I, int J) BestEnd(int n, int m, int width, int[] mat)
    {
        int bestI = 0;
        int bestJ = 0;
        int best = mat[0];
        for (int i = 0; i <= n; i++)
        {
            Consider(i, m);
        }

        for (int j = 0; j <= m; j++)
        {
            Consider(n, j);
        }

        return (bestI, bestJ);

        void Consider(int i, int j)
        {
            int score = mat[(i * width) + j];
            if (score > best || (score == best && i + j > bestI + bestJ))
            {
                (best, bestI, bestJ) = (score, i, j);
            }
        }
    }

    private static int[] Traceback(int n, int width, int endI, int endJ, int[] mat, int[] gapRef, int[] gapQuery, string reference, string query)
    {
        int[] queryOf = new int[n];
        Array.Fill(queryOf, -1);
        int i = endI;
        int j = endJ;
        char state = 'M';
        while (i > 0 && j > 0)
        {
            int at = (i * width) + j;
            switch (state)
            {
                case 'M':
                {
                    queryOf[i - 1] = j - 1;
                    int score = mat[at] - ProteinAligner.Score(reference[i - 1], query[j - 1]);
                    int diagonal = (((i - 1) * width) + j) - 1;
                    state = Choose(score, (mat[diagonal], 'M'), (gapRef[diagonal], 'X'), 'Y');
                    i--;
                    j--;
                    break;
                }

                case 'X':
                {
                    int up = ((i - 1) * width) + j;
                    state = Choose(gapRef[at], (gapRef[up] - GapExtendPenalty, 'X'), (mat[up] - GapOpenPenalty, 'M'), 'Y');
                    i--;
                    break;
                }

                default:
                {
                    int left = at - 1;
                    state = Choose(gapQuery[at], (gapQuery[left] - GapExtendPenalty, 'Y'), (mat[left] - GapOpenPenalty, 'M'), 'X');
                    j--;
                    break;
                }
            }
        }

        return queryOf;
    }

    // The first candidate state whose score equals the target, else the fallback state.
    private static char Choose(int target, (int Score, char State) first, (int Score, char State) second, char fallback)
    {
        if (first.Score == target)
        {
            return first.State;
        }

        return second.Score == target ? second.State : fallback;
    }
}
