using Seqeron.Genomics.Alignment;

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// Average Nucleotide Identity, ANIb (Goris J, Konstantinidis KT, Klappenbach JA, Coenye T, Vandamme P,
/// Tiedje JM (2007) Int J Syst Evol Microbiol 57:81-91, doi:10.1099/ijs.0.64483-0), as implemented by the
/// reference tool pyani (<c>anib.py</c>): the query is cut into consecutive 1020 nt fragments, every fragment is
/// searched against the reference with <c>blastn -task blastn -xdrop_gap_final 150 -dust no -evalue 1e-15
/// -max_target_seqs 1</c>, and the identities of the matches passing the 30 % / 70 % cut-offs are averaged.
/// </summary>
public static partial class ComparativeGenomics
{
    /// <summary>Goris et al. 2007: the query genome is "cut into consecutive 1020 nt fragments".</summary>
    private const int DefaultAniFragmentLength = 1020;

    /// <summary>Goris et al. 2007: more than 30 % identity, recalculated along the entire fragment.</summary>
    private const double DefaultAniMinIdentity = 0.30;

    /// <summary>Goris et al. 2007: an alignable region of at least 70 % of the fragment length.</summary>
    private const double DefaultAniMinAlignableFraction = 0.70;

    /// <summary>pyani ANIb: <c>blastn -evalue 1e-15</c>.</summary>
    private const double AniMaxEValue = 1e-15;

    /// <summary>pyani ANIb: <c>blastn -xdrop_gap_final 150</c>.</summary>
    private const double AniFinalXDropBits = 150.0;

    /// <summary>pyani ANIb: <c>blastn -xdrop_gap_final 150 -dust no -evalue 1e-15</c>.</summary>
    private static readonly BlastnOptions AniSearchOptions = new(AniMaxEValue, AniFinalXDropBits, Dust: false);

    /// <summary>
    /// Calculates the one-way Average Nucleotide Identity ANIb(query → reference) of Goris et al. (2007) as pyani
    /// computes it.
    /// </summary>
    /// <remarks>
    /// <para><b>Fragments.</b> The query is cut into consecutive non-overlapping fragments of
    /// <paramref name="fragmentLength"/> nt; a shorter trailing remainder is kept as its own fragment
    /// (pyani <c>fragment_fasta_files</c>).</para>
    /// <para><b>Search</b> (BLASTN, <c>-task blastn</c>): both strands, exact 11-mer seeds, ungapped extension
    /// (gap trigger 27 bits), preliminary gapped X-drop extension (30 bits) and BLAST's X-drop traceback
    /// (150 bits; NCBI <c>blast_gapalign.c</c> <c>ALIGN_EX</c> tie rules) under
    /// <see cref="SequenceAligner.BlastDna"/> (+2/−3, gap 5 + 2·k). A hit needs E ≤ 10⁻¹⁵
    /// (<see cref="BlastStatistics"/>, database = the whole reference). IUPAC ambiguity codes score as in BLASTN
    /// (N against anything −2) and do not seed. The engine is a port of the BLAST+ procedure (query lookup table and
    /// scan of the database as <c>makeblastdb</c> packs it, ungapped and preliminary gapped extensions, containment,
    /// traceback start, removal of alignments sharing an end point); it is not NCBI's code. For a query with ambiguity
    /// codes other than N it keeps the ungapped λ and K of an unambiguous query (BLAST+ computes them from the query
    /// composition), so a hit at the word finder's cut-off can differ. Records over BLAST+'s chunk size
    /// (5,000,000 letters) are searched up to the traceback in overlapping chunks, as BLAST+ does.</para>
    /// <para><b>Filter and mean.</b> A fragment counts when identities / fragment length &gt;
    /// <paramref name="minIdentity"/> and (alignment columns − gap columns) / fragment length ≥
    /// <paramref name="minAlignableFraction"/>. ANI is the mean, over those fragments, of the BLAST identity of the
    /// match (identities / alignment columns; pyani <c>blast_pid</c>).</para>
    /// <para>Because of the 11-mer seeds and the E-value cut-off, sequences of a few dozen nucleotides or less
    /// cannot produce a hit (result 0).</para>
    /// </remarks>
    /// <param name="querySequence">Query genome (the one that is fragmented).</param>
    /// <param name="referenceSequence">Reference genome searched (both strands).</param>
    /// <param name="fragmentLength">Fragment length in nucleotides (default 1020).</param>
    /// <param name="minIdentity">Identity cut-off over the fragment length (default 0.30).</param>
    /// <param name="minAlignableFraction">Alignable-region cut-off over the fragment length (default 0.70).</param>
    /// <param name="gapped">
    /// <see langword="true"/> (default): gapped BLASTN, the ANIb definition. <see langword="false"/>: ungapped
    /// search (<c>blastn -ungapped</c>), a variant that ends every match at the first insertion or deletion.
    /// </param>
    /// <returns>ANI as a fraction in [0, 1]; 0 when an input is null/empty or no fragment has a qualifying hit.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="fragmentLength"/> is not positive, or a cut-off is
    /// outside [0, 1] or NaN (all ANI methods).</exception>
    public static double CalculateANI(
        string querySequence,
        string referenceSequence,
        int fragmentLength = DefaultAniFragmentLength,
        double minIdentity = DefaultAniMinIdentity,
        double minAlignableFraction = DefaultAniMinAlignableFraction,
        bool gapped = true)
    {
        ArgumentGuard.ThrowIfNotFraction(minIdentity);
        ArgumentGuard.ThrowIfNotFraction(minAlignableFraction);
        if (string.IsNullOrEmpty(querySequence) || string.IsNullOrEmpty(referenceSequence))
            return 0;

        return CalculateAniForContigs(
            [querySequence], [referenceSequence], fragmentLength, minIdentity, minAlignableFraction, gapped);
    }

    /// <summary>
    /// <see cref="CalculateANI"/> for multi-sequence (draft) genomes: every query record is fragmented on its own,
    /// all reference records form the BLAST database, and each fragment uses its best-scoring reference record
    /// (<c>-max_target_seqs 1</c>), as pyani does with multi-FASTA input.
    /// </summary>
    /// <param name="querySequences">Query contigs / replicons; null or empty entries are ignored.</param>
    /// <param name="referenceSequences">Reference contigs / replicons; null or empty entries are ignored.</param>
    /// <param name="fragmentLength">See <see cref="CalculateANI"/>.</param>
    /// <param name="minIdentity">See <see cref="CalculateANI"/>.</param>
    /// <param name="minAlignableFraction">See <see cref="CalculateANI"/>.</param>
    /// <param name="gapped">See <see cref="CalculateANI"/>.</param>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="fragmentLength"/> is not positive.</exception>
    public static double CalculateAniForContigs(
        IReadOnlyList<string> querySequences,
        IReadOnlyList<string> referenceSequences,
        int fragmentLength = DefaultAniFragmentLength,
        double minIdentity = DefaultAniMinIdentity,
        double minAlignableFraction = DefaultAniMinAlignableFraction,
        bool gapped = true)
    {
        ArgumentGuard.ThrowIfNotFraction(minIdentity);
        ArgumentGuard.ThrowIfNotFraction(minAlignableFraction);
        ArgumentNullException.ThrowIfNull(querySequences);
        ArgumentNullException.ThrowIfNull(referenceSequences);
        if (fragmentLength <= 0)
            throw new ArgumentOutOfRangeException(nameof(fragmentLength), "Fragment length must be positive.");

        var subjects = referenceSequences
            .Where(r => !string.IsNullOrEmpty(r))
            .Select(r => new BlastnSubject(NormalizeBlastnSequence(r)))
            .ToList();
        if (subjects.Count == 0)
            return 0;

        long databaseLength = subjects.Sum(s => (long)s.Sequence.Length);
        double sum = 0;
        int count = 0;
        foreach (string record in querySequences)
        {
            if (string.IsNullOrEmpty(record))
                continue;

            string query = NormalizeBlastnSequence(record);
            for (int start = 0; start < query.Length; start += fragmentLength)
            {
                string fragment = query.Substring(start, Math.Min(fragmentLength, query.Length - start));
                double? identity = BestAniMatch(
                    fragment, subjects, databaseLength, gapped, minIdentity, minAlignableFraction);
                if (identity is { } value)
                {
                    sum += value;
                    count++;
                }
            }
        }

        return count > 0 ? sum / count : 0;
    }

    /// <summary>
    /// Calculates the reciprocal (two-way) ANI: the mean of ANIb(A → B) and ANIb(B → A). Goris et al. (2007)
    /// also ran the "reverse searching ... to provide reciprocal values".
    /// </summary>
    /// <param name="genomeA">First genome.</param>
    /// <param name="genomeB">Second genome.</param>
    /// <param name="fragmentLength">See <see cref="CalculateANI"/>.</param>
    /// <param name="minIdentity">See <see cref="CalculateANI"/>.</param>
    /// <param name="minAlignableFraction">See <see cref="CalculateANI"/>.</param>
    /// <param name="gapped">See <see cref="CalculateANI"/>.</param>
    /// <returns>The mean of the two directional values, or 0 when an input is null/empty.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="fragmentLength"/> is not positive.</exception>
    public static double CalculateReciprocalAni(
        string genomeA,
        string genomeB,
        int fragmentLength = DefaultAniFragmentLength,
        double minIdentity = DefaultAniMinIdentity,
        double minAlignableFraction = DefaultAniMinAlignableFraction,
        bool gapped = true)
    {
        ArgumentGuard.ThrowIfNotFraction(minIdentity);
        ArgumentGuard.ThrowIfNotFraction(minAlignableFraction);
        if (string.IsNullOrEmpty(genomeA) || string.IsNullOrEmpty(genomeB))
            return 0;

        double forward = CalculateANI(genomeA, genomeB, fragmentLength, minIdentity, minAlignableFraction, gapped);
        double reverse = CalculateANI(genomeB, genomeA, fragmentLength, minIdentity, minAlignableFraction, gapped);
        return (forward + reverse) / 2.0;
    }

    /// <summary>
    /// Reciprocal (two-way) ANI of multi-sequence (draft) genomes: the mean of
    /// <see cref="CalculateAniForContigs"/> A → B and B → A, as <see cref="CalculateReciprocalAni"/> does for single
    /// sequences (Goris et al. 2007).
    /// </summary>
    /// <param name="contigsA">Contigs / replicons of the first genome.</param>
    /// <param name="contigsB">Contigs / replicons of the second genome.</param>
    /// <param name="fragmentLength">See <see cref="CalculateANI"/>.</param>
    /// <param name="minIdentity">See <see cref="CalculateANI"/>.</param>
    /// <param name="minAlignableFraction">See <see cref="CalculateANI"/>.</param>
    /// <param name="gapped">See <see cref="CalculateANI"/>.</param>
    /// <returns>The mean of the two directional values, or 0 when a genome has no sequence.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="fragmentLength"/> is not positive.</exception>
    public static double CalculateReciprocalAniForContigs(
        IReadOnlyList<string> contigsA,
        IReadOnlyList<string> contigsB,
        int fragmentLength = DefaultAniFragmentLength,
        double minIdentity = DefaultAniMinIdentity,
        double minAlignableFraction = DefaultAniMinAlignableFraction,
        bool gapped = true)
    {
        ArgumentGuard.ThrowIfNotFraction(minIdentity);
        ArgumentGuard.ThrowIfNotFraction(minAlignableFraction);
        ArgumentNullException.ThrowIfNull(contigsA);
        ArgumentNullException.ThrowIfNull(contigsB);
        if (contigsA.All(string.IsNullOrEmpty) || contigsB.All(string.IsNullOrEmpty))
            return 0;

        double forward = CalculateAniForContigs(contigsA, contigsB, fragmentLength, minIdentity, minAlignableFraction, gapped);
        double reverse = CalculateAniForContigs(contigsB, contigsA, fragmentLength, minIdentity, minAlignableFraction, gapped);
        return (forward + reverse) / 2.0;
    }

    /// <summary>
    /// BLAST identity (identities / columns) of the fragment's best match passing both cut-offs, or null. Only the
    /// reference record holding the highest-scoring alignment is considered (<c>-max_target_seqs 1</c>); within it
    /// the highest-scoring alignment that passes is used (pyani takes the first passing row per query).
    /// </summary>
    private static double? BestAniMatch(
        string fragment, List<BlastnSubject> subjects, long databaseLength, bool gapped,
        double minIdentity, double minAlignableFraction)
    {
        var hits = SearchBlastn(fragment, subjects, databaseLength, gapped, AniSearchOptions);
        if (hits.Count == 0)
            return null;

        int bestSubject = hits.MaxBy(h => h.Score).Subject;
        double length = fragment.Length;
        foreach (var hit in hits.Where(h => h.Subject == bestSubject).OrderByDescending(h => h.Score))
        {
            if (hit.Identities / length > minIdentity
                && (hit.Columns - hit.GapColumns) / length >= minAlignableFraction)
                return hit.Identities / (double)hit.Columns;
        }

        return null;
    }
}
