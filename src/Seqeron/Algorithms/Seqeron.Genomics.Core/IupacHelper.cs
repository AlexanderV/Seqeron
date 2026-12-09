namespace Seqeron.Genomics.Core
{
    /// <summary>
    /// Helper methods for IUPAC nucleotide code matching.
    /// Implements the IUPAC-IUB 1970/NC-IUB 1984 nucleotide ambiguity code standard.
    /// Only the 15 standard codes (A, C, G, T, N, R, Y, S, W, K, M, B, D, H, V) are accepted.
    /// </summary>
    public static class IupacHelper
    {
        /// <summary>
        /// Determines whether <paramref name="code"/> is one of the 15 IUPAC DNA nucleotide codes
        /// A, C, G, T, N, R, Y, S, W, K, M, B, D, H, V (upper case only) — exactly the set accepted by
        /// <see cref="MatchesIupac"/> and Biopython <c>IUPACData.ambiguous_dna_letters</c>.
        /// </summary>
        public static bool IsNucleotideCode(char code) => code is
            'A' or 'C' or 'G' or 'T' or 'N' or 'R' or 'Y' or 'S' or 'W' or 'K' or 'M' or 'B' or 'D' or 'H' or 'V';

        /// <summary>
        /// The one validation of an IUPAC DNA pattern shared by the degenerate motif search (<c>MotifFinder.FindDegenerateMotif</c>) and the
        /// Hamming matcher (<c>ApproximateMatcher.FindWithMismatches</c> with <c>iupacPattern</c>): every symbol of the (already upper-cased)
        /// pattern must be one of the 15 codes of <see cref="IsNucleotideCode"/>.
        /// </summary>
        /// <param name="upperPattern">The pattern, upper-cased by the caller.</param>
        /// <param name="subject">How the message names the pattern (<c>"motif pattern"</c> or <c>"pattern"</c>).</param>
        /// <param name="paramName">The parameter name of the <see cref="ArgumentException"/>.</param>
        /// <exception cref="ArgumentException">A symbol is not an IUPAC DNA code.</exception>
        public static void ValidatePattern(string upperPattern, string subject, string paramName)
        {
            for (int i = 0; i < upperPattern.Length; i++)
            {
                if (!IsNucleotideCode(upperPattern[i]))
                {
                    throw new ArgumentException(
                        $"Invalid IUPAC code '{upperPattern[i]}' at position {i} in {subject}. " +
                        "Valid codes: A, C, G, T, N, R, Y, S, W, K, M, B, D, H, V.",
                        paramName);
                }
            }
        }

        /// <summary>
        /// Determines if a nucleotide matches an IUPAC ambiguity code.
        /// </summary>
        /// <param name="nucleotide">The nucleotide to check (A, C, G, T).</param>
        /// <param name="iupacCode">The IUPAC code (A, C, G, T, N, R, Y, S, W, K, M, B, D, H, V).</param>
        /// <returns>True if the nucleotide matches the IUPAC code.</returns>
        public static bool MatchesIupac(char nucleotide, char iupacCode) => iupacCode switch
        {
            'A' => nucleotide == 'A',
            'C' => nucleotide == 'C',
            'G' => nucleotide == 'G',
            'T' => nucleotide == 'T',
            'N' => nucleotide is 'A' or 'C' or 'G' or 'T',
            'R' => nucleotide is 'A' or 'G',          // puRine
            'Y' => nucleotide is 'C' or 'T',          // pYrimidine
            'S' => nucleotide is 'G' or 'C',          // Strong
            'W' => nucleotide is 'A' or 'T',          // Weak
            'K' => nucleotide is 'G' or 'T',          // Keto
            'M' => nucleotide is 'A' or 'C',          // aMino
            'B' => nucleotide is 'C' or 'G' or 'T',   // not A
            'D' => nucleotide is 'A' or 'G' or 'T',   // not C
            'H' => nucleotide is 'A' or 'C' or 'T',   // not G
            'V' => nucleotide is 'A' or 'C' or 'G',   // not T
            _ => throw new ArgumentOutOfRangeException(
                nameof(iupacCode), iupacCode,
                "Not a valid IUPAC nucleotide code. Valid codes: A, C, G, T, N, R, Y, S, W, K, M, B, D, H, V.")
        };
    }
}
