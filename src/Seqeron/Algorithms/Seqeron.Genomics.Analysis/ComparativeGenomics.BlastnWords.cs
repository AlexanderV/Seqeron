using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// The database records and the query of the BLASTN search; lookup table, word finder and ungapped extension are the
/// shared BLAST+ stages (<c>Seqeron.Genomics.Alignment.BlastnStages</c>).
/// </summary>
public static partial class ComparativeGenomics
{
    /// <summary>A database record: the sequence, its packed form and word indexes of the scanned positions.</summary>
    private sealed class BlastnSubject
    {
        public BlastnSubject(string sequence)
        {
            Sequence = sequence;
            Packed = PackBlastnSubject(sequence);
            Words = WordsOf(Packed);
        }

        // A chunk of a long record: a window of its packed form (the ambiguities are drawn over the whole record).
        private BlastnSubject(string sequence, string packed)
        {
            Sequence = sequence;
            Packed = packed;
            Words = WordsOf(Packed);
        }

        private IReadOnlyList<(int Offset, BlastnSubject Chunk)>? _chunks;

        /// <summary>
        /// The pieces the word finder and the preliminary gapped stage see (<c>s_GetNextSubjectChunk</c>): records
        /// longer than <c>MAX_DBSEQ_LEN</c> are cut into chunks of that length overlapping by
        /// <c>DBSEQ_CHUNK_OVERLAP</c> (a chunk starts on a 4-letter boundary of the packed sequence).
        /// </summary>
        public IReadOnlyList<(int Offset, BlastnSubject Chunk)> Chunks()
        {
            if (_chunks is not null)
                return _chunks;

            if (Packed.Length <= BlastnMaxSubjectChunk)
                return _chunks = [(0, this)];

            var chunks = new List<(int, BlastnSubject)>();
            for (int next = 0; next < Packed.Length;)
            {
                int offset = next - next % 4;
                int length = Math.Min(BlastnMaxSubjectChunk, Packed.Length - offset);
                chunks.Add((offset, new BlastnSubject(
                    Sequence.Substring(offset, length), Packed.Substring(offset, length))));
                next = offset + length < Packed.Length ? offset + length - BlastnChunkOverlap : Packed.Length;
            }

            return _chunks = chunks;
        }

        /// <summary>The record with its ambiguity codes (used by the traceback).</summary>
        public string Sequence { get; }

        /// <summary>The record as stored in a BLAST database: every ambiguity replaced by one of its bases.</summary>
        public string Packed { get; }

        /// <summary><see cref="Packed"/> as the word finder scans it.</summary>
        public BlastnStages.Subject Words { get; }

        // Packed holds only A, C, G and T: codes 0-3.
        private static BlastnStages.Subject WordsOf(string packed)
        {
            var codes = new byte[packed.Length];
            for (int i = 0; i < codes.Length; i++)
                codes[i] = (byte)BlastnBlastnaCode(packed[i]);
            return new BlastnStages.Subject(codes);
        }
    }

    /// <summary>The 2-bit form of a database sequence as <c>makeblastdb</c> writes it
    /// (<c>BlastnStages.PackSubject</c>).</summary>
    private static string PackBlastnSubject(string sequence)
    {
        if (!sequence.AsSpan().ContainsAnyExcept("ACGT"))
            return sequence;

        var sets = new byte[sequence.Length];
        for (int i = 0; i < sets.Length; i++)
            sets[i] = (byte)BlastnBaseMask(sequence[i]);
        return string.Create(sequence.Length, BlastnStages.PackSubject(sets), static (span, packed) =>
        {
            for (int i = 0; i < span.Length; i++)
                span[i] = "ACGT"[System.Numerics.BitOperations.TrailingZeroCount(packed[i])];
        });
    }

    /// <summary>BLASTNA code of an upper-case IUPAC nucleotide (A 0, C 1, G 2, T 3, R 4 … N 14).</summary>
    private static int BlastnBlastnaCode(char c) => c switch
    {
        'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, 'R' => 4, 'Y' => 5, 'M' => 6, 'K' => 7,
        'W' => 8, 'S' => 9, 'B' => 10, 'D' => 11, 'H' => 12, 'V' => 13, _ => 14,
    };

    /// <summary><c>blastna</c> codes of a normalized sequence.</summary>
    private static byte[] BlastnaCodes(string sequence)
    {
        var codes = new byte[sequence.Length];
        for (int i = 0; i < codes.Length; i++)
            codes[i] = (byte)BlastnBlastnaCode(sequence[i]);
        return codes;
    }

    // Column scores of a blastna query code against a packed subject base; the sentinel stops every extension.
    private static readonly int[,] BlastnWordMatrix = BuildBlastnWordMatrix();

    private static int[,] BuildBlastnWordMatrix()
    {
        const string codes = "ACGTRYMKWSBDHVN";
        var matrix = new int[16, 4];
        for (int q = 0; q < 16; q++)
        {
            for (int s = 0; s < 4; s++)
                matrix[q, s] = q == BlastnStages.Sentinel ? -100_000 : BlastnColumnScore(codes[q], codes[s]);
        }

        return matrix;
    }
}
