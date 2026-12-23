namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region GenerateNeoantigenPeptides

    /// <summary>
    /// Shortest MHC class I peptide length (8-mer) over which candidate neoantigen windows are enumerated.
    /// Source: Jurtz et al. (2017) NetMHCpan-4.0, <i>J. Immunol.</i> 199(9):3360–3368 — class I predictions
    /// are made for peptides of length 8–14; the NetMHCpan-4.1 web service offers 8/9/10/11/12/13/14-mer
    /// peptide options (https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/). pVACtools restricts the
    /// canonical class I neoantigen search to lengths 8–11 (Hundal et al. 2020, <i>Cancer Immunol. Res.</i>
    /// 8(3):409–420 — "8–11-mer for Class I MHC").
    /// </summary>
    public const int MhcClassIMinPeptideLength = 8;

    /// <summary>
    /// Longest MHC class I peptide length (14-mer) over which candidate neoantigen windows are enumerated by
    /// default. Source: the NetMHCpan-4.1 class I service offers 8/9/10/11/12/13/14-mer peptide options
    /// (Reynisson et al. 2020, <i>Nucleic Acids Res.</i> 48(W1):W449–W454, doi:10.1093/nar/gkaa379;
    /// https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/), and the MHCflurry pan-allele peptide
    /// encoding admits up to 15-mers (<see cref="MhcflurryAffinityPredictor.PeptideMaxLength"/> = 15; O'Donnell
    /// et al. 2020, <i>Cell Systems</i> 11(1):42–48). The default upper bound follows NetMHCpan-4.1's
    /// class I window (8–14); callers may pass <c>maxLength</c> up to 15 to reach the MHCflurry encoding ceiling.
    /// (The earlier 8–11 default mirrored pVACtools' canonical search — Hundal et al. 2020, <i>Cancer Immunol.
    /// Res.</i> 8(3):409–420 — and remains reachable by passing <c>maxLength: 11</c>.)
    /// </summary>
    public const int MhcClassIMaxPeptideLength = 14;

    /// <summary>
    /// A candidate neoantigen peptide: a fixed-length window of the mutant protein that spans the mutated
    /// residue, paired with the wild-type peptide occupying the same coordinates (the agretope). Mutant and
    /// wild-type peptides differ only at the substituted residue (Hundal et al. 2020, <i>Cancer Immunol.
    /// Res.</i> 8(3):409–420; agretopicity is the differential binding of these two — Wells et al. 2020,
    /// <i>Cell</i> 183(3):818–834).
    /// </summary>
    /// <param name="Length">Peptide length k (number of residues), in [<see cref="MhcClassIMinPeptideLength"/>,
    /// <see cref="MhcClassIMaxPeptideLength"/>].</param>
    /// <param name="StartPosition">1-based position in the protein of the first residue of the window.</param>
    /// <param name="MutantPeptide">The k-mer taken from the mutant protein (carries the substituted residue).</param>
    /// <param name="WildTypePeptide">The k-mer at the same coordinates in the wild-type protein (the agretope).</param>
    /// <param name="MutationOffset">0-based offset of the mutated residue within the peptide window.</param>
    public readonly record struct NeoantigenPeptide(
        int Length,
        int StartPosition,
        string MutantPeptide,
        string WildTypePeptide,
        int MutationOffset);

    /// <summary>
    /// Generates the candidate MHC class I neoantigen peptide windows arising from a single somatic missense
    /// (amino-acid substitution) mutation. For each peptide length k the method enumerates every length-k
    /// window of the mutant protein that <b>spans</b> the mutated residue, and pairs it with the wild-type
    /// window at the same coordinates (the agretope). This is the windowing step of neoantigen prediction as
    /// defined by pVACtools (Hundal et al. 2020) and the 21-mer ± 10-flank construction of ProGeo-neo (Li et
    /// al. 2020, <i>BMC Med. Genomics</i> 13:52): a 21-mer with 10 residues flanking the substitution on each
    /// side contains exactly the 8–11-mer windows that overlap the mutation.
    /// <para>
    /// Binding affinity / IC50 is NOT computed here — that requires a trained MHC-binding model. The bundled
    /// <see cref="MhcflurryAffinityPredictor"/> port scores any window of length 8–15 (with caller-supplied
    /// weights); the default upper bound here is 14, matching the NetMHCpan-4.1 class I peptide window
    /// (pVACseq's own default <c>--class-i-epitope-length</c> is 8,9,10,11 — pass <c>maxLength: 11</c> to
    /// reproduce it).
    /// </para>
    /// <para>
    /// <b>pVACseq equivalence.</b> This method reproduces the missense path of pVACseq (griffithlab/pVACtools
    /// <c>pvactools/lib/fasta_generator.py</c>, <c>run_utils.py</c>, <c>output_parser.py</c>; the files read are
    /// byte-identical to the PyPI wheel pvactools 7.1.7). For every length k, independently
    /// (<c>pipeline.py</c> l.277-288: one FASTA per epitope length, <c>flanking_sequence_length = k − 1</c>):
    /// </para>
    /// <list type="number">
    /// <item><description><b>Window.</b> The wild-type sub-sequence is the (2k−1)-residue window centred on the
    /// substitution, clamped at the protein ends (<c>get_wildtype_subsequence</c>, l.70-96); the mutant
    /// sub-sequence is the same window with the residue replaced (l.270).</description></item>
    /// <item><description><b>Supported residues.</b> One residue that is not one of the 20 upper-case standard amino
    /// acids (<c>supported_amino_acids()</c>, <c>run_utils.py</c> l.172-173; here
    /// <see cref="ProteinSequence.StandardAminoAcids"/>) is trimmed from the start and one from the end of the
    /// wild-type window and, separately, of the mutant window; if any non-standard residue is left inside either
    /// window the length k is skipped ("unsupported amino acid … Skipping entry", l.272-286). So <c>X</c>, <c>U</c>,
    /// <c>*</c>, <c>B</c>, <c>Z</c>, <c>J</c>, <c>O</c> and lower-case letters in the protein are tolerated only at the
    /// very ends of the window (a trailing stop of a translated protein is trimmed this way) and never appear in a
    /// returned peptide.</description></item>
    /// <item><description><b>No novel epitope.</b> If every k-mer of the (trimmed) mutant window already occurs in
    /// the (trimmed) wild-type window, nothing is emitted for this k ("This variant does not result in any novel
    /// epitopes", l.288-292). This is reachable only in low-complexity repeats: e.g. <c>AGGGGGGGGAGGG</c>, A10G,
    /// k = 8 yields nothing while k = 9..13 do. It is a per-length, whole-variant decision: when it fires, even the
    /// spanning windows are dropped. A trimmed window shorter than k also yields nothing (l.297-298).</description></item>
    /// <item><description><b>Reported rows.</b> The k-mers of the mutant window that differ from the wild-type k-mer
    /// at the same position (<c>output_parser.py</c> l.564-583, l.1031) are exactly the windows that span the
    /// substitution; each is paired with the wild-type k-mer at the same protein coordinates.</description></item>
    /// </list>
    /// <para>
    /// Documented divergences from pVACseq (both only matter for non-standard input): (1) pVACseq pairs a mutant
    /// k-mer with the wild-type k-mer at the same index of the <i>trimmed</i> wild-type window; when the wild-type
    /// residue AT the substitution is itself non-standard and sits at the window end, only the wild-type window is
    /// trimmed, the two indexes disagree and pVACseq's own output parser fails (<c>output_parser.py</c> l.568-571,
    /// <c>pdb.set_trace()</c>) or mis-pairs. Here every pair is taken at identical protein coordinates and a pair whose
    /// wild-type peptide holds a non-standard residue is not emitted (it cannot be scored). (2) A stop-gain at
    /// residue 1 makes pVACseq raise <c>IndexError</c> (empty mutant sub-sequence, l.280); here it yields an empty list.
    /// Self-similarity filtering against the whole proteome is a separate step (NEO-SELF-001).
    /// </para>
    /// <para>
    /// Frameshift, in-frame insertion/deletion and fusion peptides (<c>downstream_sequence_length</c>,
    /// proximal variants) are other units (NEO-FRAMESHIFT-001, NEO-INFRAME-001, NEO-FUSION-001).
    /// </para>
    /// </summary>
    /// <param name="wildTypeProtein">The wild-type (reference) protein sequence (one-letter amino-acid codes, upper
    /// case). Non-standard residues are handled as described above (trimmed at the window ends, otherwise the length is
    /// skipped); the sequence itself is not rejected.</param>
    /// <param name="mutantResidue">The substituted (mutant) amino acid: one of the 20 upper-case standard amino acids
    /// <c>ACDEFGHIKLMNPQRSTVWY</c>, or <c>'*'</c> for a stop-gain (which yields no peptides). Any other character
    /// (<c>X</c>, <c>U</c>, <c>B</c>, lower case, a digit, a space, …) is rejected.</param>
    /// <param name="mutationPosition">1-based position of the substituted residue within the protein.</param>
    /// <param name="minLength">Minimum peptide length (default <see cref="MhcClassIMinPeptideLength"/>).</param>
    /// <param name="maxLength">Maximum peptide length (default <see cref="MhcClassIMaxPeptideLength"/>); lengths above
    /// the protein length are skipped, so any value up to <see cref="int.MaxValue"/> is safe.</param>
    /// <returns>
    /// All candidate peptides, ordered by length ascending then by start position ascending. Empty if no
    /// window of any requested length fits within the protein bounds while spanning the mutation, if pVACseq's rules
    /// above drop every requested length, or if <paramref name="mutantResidue"/> is the stop symbol <c>'*'</c> (a
    /// stop-gain/nonsense substitution truncates the protein before the mutated position, so no novel peptide spans it
    /// — pVACseq <c>fasta_generator.py</c> truncates the mutant sequence at the stop and skips the variant).
    /// </returns>
    /// <exception cref="ArgumentNullException"><paramref name="wildTypeProtein"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// The protein is empty; <paramref name="mutantResidue"/> is neither a standard amino acid nor <c>'*'</c>; the
    /// wild-type residue at the mutation position already equals the mutant residue (not a substitution); or the length
    /// range is invalid (min &gt; max, or min &lt; 1).
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="mutationPosition"/> is outside [1, protein length].
    /// </exception>
    public static IReadOnlyList<NeoantigenPeptide> GenerateNeoantigenPeptides(
        string wildTypeProtein,
        char mutantResidue,
        int mutationPosition,
        int minLength = MhcClassIMinPeptideLength,
        int maxLength = MhcClassIMaxPeptideLength)
    {
        ArgumentNullException.ThrowIfNull(wildTypeProtein);

        if (wildTypeProtein.Length == 0)
        {
            throw new ArgumentException("Protein sequence must be non-empty.", nameof(wildTypeProtein));
        }

        if (minLength < 1)
        {
            throw new ArgumentException($"Minimum peptide length must be at least 1; got {minLength}.", nameof(minLength));
        }

        if (maxLength < minLength)
        {
            throw new ArgumentException(
                $"Maximum peptide length ({maxLength}) must be ≥ minimum ({minLength}).", nameof(maxLength));
        }

        if (mutationPosition < 1 || mutationPosition > wildTypeProtein.Length)
        {
            throw new ArgumentOutOfRangeException(
                nameof(mutationPosition),
                mutationPosition,
                $"Mutation position must be in [1, {wildTypeProtein.Length}].");
        }

        int mutationIndex = mutationPosition - 1; // 0-based index of the substituted residue.
        char wildTypeResidue = wildTypeProtein[mutationIndex];
        // The mutant residue is validated like pVACseq's supported_amino_acids() (run_utils.py l.172-173): the 20
        // upper-case standard amino acids, plus the stop symbol '*' (fasta_generator.py l.192-199).
        if (mutantResidue != StopCodonSymbol && !IsSupportedNeoantigenResidue(mutantResidue))
        {
            throw new ArgumentException(
                $"Mutant residue '{mutantResidue}' (U+{(int)mutantResidue:X4}) must be one of the 20 upper-case standard " +
                "amino acids (ACDEFGHIKLMNPQRSTVWY) or the stop symbol '*'.", nameof(mutantResidue));
        }

        if (wildTypeResidue == mutantResidue)
        {
            throw new ArgumentException(
                $"Mutant residue '{mutantResidue}' equals the wild-type residue at position {mutationPosition}; " +
                "a missense mutation requires a different amino acid.", nameof(mutantResidue));
        }

        // Stop-gain (nonsense) substitution: translation terminates AT the mutated codon, so the mutant
        // protein is the wild-type prefix P[1..p-1] and no residue exists at the mutation position — no window
        // can span it and every mutant k-mer is already a wild-type (self) k-mer. pVACseq reproduces exactly
        // this: its FastaGenerator truncates the mutant subsequence at the '*' ("stop_codon_added": mutant =
        // wildtype[:mutation_start] + mutant_aa.split('*')[0]) and then skips the variant because
        // "This variant does not result in any novel epitopes" (griffithlab/pVACtools,
        // pvactools/lib/fasta_generator.py). Result: zero candidate peptides — never windows carrying '*'.
        if (mutantResidue == StopCodonSymbol)
        {
            return Array.Empty<NeoantigenPeptide>();
        }

        // The mutant protein differs from the wild type only at the substituted residue.
        char[] mutantChars = wildTypeProtein.ToCharArray();
        mutantChars[mutationIndex] = mutantResidue;
        string mutantProtein = new(mutantChars);

        var peptides = new List<NeoantigenPeptide>();
        int proteinLength = wildTypeProtein.Length;

        // Lengths above the protein length have no window (pVACseq: the sub-sequence is shorter than k, so it is
        // skipped); clamping also keeps maxLength = int.MaxValue from looping (k++ would overflow).
        int lastLength = Math.Min(maxLength, proteinLength);
        for (int k = minLength; k <= lastLength; k++)
        {
            AppendPvacseqMissensePeptides(peptides, wildTypeProtein, mutantProtein, mutationIndex, k);
        }

        return peptides;
    }

    /// <summary>
    /// True for the 20 upper-case standard amino acids — pVACtools <c>run_utils.supported_amino_acids()</c>
    /// (<c>run_utils.py</c> l.172-173). Same set as the canonical <see cref="ProteinSequence.StandardAminoAcids"/>.
    /// (<see cref="MhcflurryAffinityPredictor.IsSupportedPeptide"/> is not used: it gates the length to 5–15 and accepts
    /// lower case, as mhcflurry upper-cases peptides, while pVACseq's list is case-sensitive.)
    /// </summary>
    private static bool IsSupportedNeoantigenResidue(char residue) => ProteinSequence.StandardAminoAcids.Contains(residue);

    /// <summary>
    /// pVACseq <c>FastaGenerator.execute</c> for one missense variant and one epitope length k: builds the
    /// sub-sequences, applies the supported-residue and no-novel-epitope rules and appends the reported k-mers.
    /// Line references are to <c>pvactools/lib/fasta_generator.py</c> (pvactools 7.1.7 = GitHub master, 2026-12-23).
    /// </summary>
    private static void AppendPvacseqMissensePeptides(
        List<NeoantigenPeptide> peptides, string wildTypeProtein, string mutantProtein, int mutationIndex, int k)
    {
        int proteinLength = wildTypeProtein.Length;

        // pipeline.py l.285: flanking_sequence_length = epitope_length - 1. get_wildtype_subsequence (l.70-96): the
        // window is min(2*flank + 1, L) residues; near the N-terminus it is the protein prefix, near the C-terminus the
        // protein suffix, otherwise it is centred on the substitution.
        int flank = k - 1;
        int windowLength = Math.Min(2 * flank + 1, proteinLength);
        int windowStart;
        if (mutationIndex < flank)
        {
            windowStart = 0;
        }
        else if (proteinLength - 1 - mutationIndex < flank)
        {
            windowStart = proteinLength - windowLength;
        }
        else
        {
            windowStart = mutationIndex - flank;
        }
        int windowEnd = windowStart + windowLength;

        // l.272-286: one unsupported residue is cut off each end of the wild-type and of the mutant window; any left
        // inside → the entry is skipped for this length.
        (int wtStart, int wtEnd) = TrimUnsupportedEnds(wildTypeProtein, windowStart, windowEnd);
        (int mtStart, int mtEnd) = TrimUnsupportedEnds(mutantProtein, windowStart, windowEnd);
        if (!AllSupported(wildTypeProtein, wtStart, wtEnd) || !AllSupported(mutantProtein, mtStart, mtEnd))
        {
            return;
        }

        // l.288-292: determine_neoepitopes(mutant_subsequence, k); if every one of them is a substring of the
        // wild-type sub-sequence the variant yields no novel epitope for this length. (An empty list, i.e. a trimmed
        // mutant window shorter than k, is "all in" as well, which is also l.297-298.)
        ReadOnlySpan<char> wildTypeWindow = wildTypeProtein.AsSpan(wtStart, wtEnd - wtStart);
        bool anyNovel = false;
        for (int s = mtStart; s + k <= mtEnd && !anyNovel; s++)
        {
            anyNovel = wildTypeWindow.IndexOf(mutantProtein.AsSpan(s, k), StringComparison.Ordinal) < 0;
        }
        if (!anyNovel || wtEnd - wtStart < k || mtEnd - mtStart < k)
        {
            return;
        }

        // Reported rows (output_parser.py l.1031): the mutant k-mers that differ from the wild-type k-mer at the same
        // position are the windows spanning the substitution, s ∈ [mutationIndex-k+1, mutationIndex]; both peptides
        // must lie inside the trimmed windows (so that neither holds a non-standard residue).
        int firstStart = Math.Max(Math.Max(wtStart, mtStart), mutationIndex - k + 1);
        int lastStart = Math.Min(mutationIndex, Math.Min(wtEnd, mtEnd) - k);
        for (int start = firstStart; start <= lastStart; start++)
        {
            peptides.Add(new NeoantigenPeptide(
                k,
                start + 1,
                mutantProtein.Substring(start, k),
                wildTypeProtein.Substring(start, k),
                mutationIndex - start));
        }
    }

    /// <summary>fasta_generator.py l.273-276 / l.280-283: drop ONE unsupported residue at the start, then ONE at the end.</summary>
    private static (int Start, int End) TrimUnsupportedEnds(string protein, int start, int end)
    {
        if (end > start && !IsSupportedNeoantigenResidue(protein[start]))
        {
            start++;
        }
        if (end > start && !IsSupportedNeoantigenResidue(protein[end - 1]))
        {
            end--;
        }
        return (start, end);
    }

    /// <summary>fasta_generator.py l.277 / l.284: <c>all(c in supported_aas for c in sub_sequence)</c>.</summary>
    private static bool AllSupported(string protein, int start, int end)
    {
        for (int i = start; i < end; i++)
        {
            if (!IsSupportedNeoantigenResidue(protein[i]))
            {
                return false;
            }
        }
        return true;
    }

    #endregion


    #region ClassifyMhcBinding

    /// <summary>
    /// MHC molecule class for peptide-binding classification. Class I and class II have different accepted
    /// peptide-length ranges and different %Rank cutoffs (Reynisson et al. 2020, <i>Nucleic Acids Res.</i>
    /// 48(W1):W449–W454).
    /// </summary>
    public enum MhcClass
    {
        /// <summary>MHC class I (HLA-A/B/C). Presented peptide length 8–14 (NetMHCpan-4.1 class I window).</summary>
        ClassI,

        /// <summary>MHC class II (HLA-DR/DQ/DP). Peptide length 13–25 (the IEDB "typical" range).</summary>
        ClassII
    }

    /// <summary>
    /// Binding-strength category assigned to a peptide–MHC pair from a caller-supplied predicted affinity
    /// (IC50) or %Rank. Categories follow the IEDB / NetMHCpan strong-/weak-binder convention.
    /// </summary>
    public enum BindingStrength
    {
        /// <summary>Strong binder (IC50 &lt; 50 nM, or class I %Rank &lt; 0.5% / class II %Rank &lt; 2%).</summary>
        Strong,

        /// <summary>Weak (intermediate) binder (IC50 &lt; 500 nM, or class I %Rank &lt; 2% / class II %Rank &lt; 10%).</summary>
        Weak,

        /// <summary>Not a binder (above the weak-binder cutoff).</summary>
        NonBinder
    }

    /// <summary>
    /// IC50 (nM) below which a peptide–MHC pair is a strong (high-affinity) binder. Source: Sette et al.
    /// (1994), <i>J. Immunol.</i> 153(12):5586–5592 — "an affinity threshold of approximately 500 nM
    /// (preferably 50 nM or less) apparently determines the capacity" to elicit a CTL response; the IEDB
    /// states "Peptides with IC50 values &lt;50 nM are considered high affinity". Strict inequality.
    /// </summary>
    public const double StrongBinderIc50Nm = 50.0;

    /// <summary>
    /// IC50 (nM) below which a peptide–MHC pair is at least a weak (intermediate-affinity) binder. Source:
    /// IEDB — "&lt;500 nM intermediate affinity"; Sette et al. (1994) (≈500 nM threshold); corroborated by
    /// Roomp, Antes &amp; Lengauer (2010), <i>BMC Bioinformatics</i> 11:90 (500 nM binder demarcation). Strict
    /// inequality.
    /// </summary>
    public const double WeakBinderIc50Nm = 500.0;

    /// <summary>
    /// Class I %Rank below which a peptide is a strong binder. Source: Reynisson et al. (2020) — "by default,
    /// %Rank &lt; 0.5% and %Rank &lt; 2% thresholds are considered for detecting SBs and WBs for class I".
    /// Strict inequality.
    /// </summary>
    public const double ClassIStrongBinderRankPercent = 0.5;

    /// <summary>
    /// Class I %Rank below which a peptide is at least a weak binder. Source: Reynisson et al. (2020) (class I
    /// WB &lt; 2%). Strict inequality.
    /// </summary>
    public const double ClassIWeakBinderRankPercent = 2.0;

    /// <summary>
    /// Class II %Rank below which a peptide is a strong binder. Source: Reynisson et al. (2020) — "%Rank &lt; 2%
    /// and %Rank &lt; 10%, for SBs and WBs for class II". Strict inequality.
    /// </summary>
    public const double ClassIIStrongBinderRankPercent = 2.0;

    /// <summary>
    /// Class II %Rank below which a peptide is at least a weak binder. Source: Reynisson et al. (2020) (class
    /// II WB &lt; 10%). Strict inequality.
    /// </summary>
    public const double ClassIIWeakBinderRankPercent = 10.0;

    /// <summary>
    /// Minimum accepted peptide length for MHC class II. Source: IEDB MHC class II tool description —
    /// "Peptides binding to MHC class II molecules ... typically range between 13 and 25 amino acids long".
    /// </summary>
    public const int MhcClassIIMinPeptideLength = 13;

    /// <summary>
    /// Maximum accepted peptide length for MHC class II. Source: IEDB MHC class II tool description (13–25).
    /// </summary>
    public const int MhcClassIIMaxPeptideLength = 25;

    /// <summary>
    /// Largest finite %Rank value (a %Rank is a percentile and must lie in [0, 100]). Source: Reynisson et
    /// al. (2020) — %Rank is "the top X% scores from random natural peptides".
    /// </summary>
    private const double MaxRankPercent = 100.0;

    /// <summary>
    /// Classifies a caller-supplied predicted peptide–MHC binding affinity (IC50 in nanomolar) into
    /// <see cref="BindingStrength.Strong"/> (IC50 &lt; 50 nM), <see cref="BindingStrength.Weak"/>
    /// (IC50 &lt; 500 nM), or <see cref="BindingStrength.NonBinder"/> (IC50 ≥ 500 nM). The cutoffs are the
    /// standard IEDB / NetMHCpan convention (Sette et al. 1994; IEDB) and the boundaries are strict
    /// inequalities, so 50 nM is weak (not strong) and 500 nM is a non-binder (not weak).
    /// <para>
    /// This method does NOT predict the IC50 — that requires a trained MHC-binding model (e.g. NetMHCpan) and
    /// is caller-supplied / out of scope (ONCO-MHC-001). It only classifies a supplied value. An IC50 can be
    /// obtained from the bundled MHCflurry port with a caller-supplied weight pack
    /// (<see cref="MhcflurryAffinityPredictor.PredictIc50(IReadOnlyList{MhcflurryAffinityPredictor.Network}, string, string)"/>,
    /// <see cref="MhcflurryAffinityPredictor.PredictAndClassify"/>).
    /// </para>
    /// </summary>
    /// <param name="ic50Nm">Predicted half-maximal inhibitory concentration in nM (must be &gt; 0).</param>
    /// <returns>The binding-strength category.</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="ic50Nm"/> is not a finite value greater than 0 (IC50 is a positive concentration).
    /// </exception>
    public static BindingStrength ClassifyBindingAffinity(double ic50Nm)
    {
        if (double.IsNaN(ic50Nm) || double.IsInfinity(ic50Nm) || ic50Nm <= 0.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(ic50Nm), ic50Nm, "IC50 must be a finite concentration greater than 0 nM.");
        }

        if (ic50Nm < StrongBinderIc50Nm)
        {
            return BindingStrength.Strong;
        }

        return ic50Nm < WeakBinderIc50Nm ? BindingStrength.Weak : BindingStrength.NonBinder;
    }

    /// <summary>
    /// Classifies a caller-supplied predicted %Rank into <see cref="BindingStrength"/> using the NetMHCpan-4.1
    /// default cutoffs (Reynisson et al. 2020): class I — strong &lt; 0.5%, weak &lt; 2%; class II — strong
    /// &lt; 2%, weak &lt; 10%. The boundaries are strict inequalities (a value exactly at a cutoff falls into
    /// the weaker category).
    /// <para>
    /// This method does NOT predict the %Rank — the trained model is caller-supplied / out of scope. The bundled
    /// MHCflurry port can supply a %Rank of its own kind: <see cref="MhcflurryAffinityPredictor.PredictPercentRank"/> /
    /// <see cref="MhcflurryAffinityPredictor.PredictIc50AndPercentRank"/> return MHCflurry's affinity percent rank
    /// (<c>prediction_percentile</c>, from the caller-supplied <c>percent_ranks.csv</c> of the model release). It is
    /// MHCflurry's percentile of the IC50 among random peptides for the allele, not NetMHCpan's %Rank, and applying
    /// the NetMHCpan cutoffs below to it is the caller's choice; the cutoffs are not changed by this.
    /// </para>
    /// </summary>
    /// <param name="percentRank">Predicted %Rank as a percentile in [0, 100].</param>
    /// <param name="mhcClass">MHC class selecting the cutoff set.</param>
    /// <returns>The binding-strength category.</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="percentRank"/> is NaN or outside [0, 100] (a %Rank is a percentile).
    /// </exception>
    public static BindingStrength ClassifyBindingRank(double percentRank, MhcClass mhcClass)
    {
        if (double.IsNaN(percentRank) || percentRank < 0.0 || percentRank > MaxRankPercent)
        {
            throw new ArgumentOutOfRangeException(
                nameof(percentRank), percentRank, "%Rank must be a percentile in [0, 100].");
        }

        double strongCutoff = mhcClass == MhcClass.ClassI
            ? ClassIStrongBinderRankPercent
            : ClassIIStrongBinderRankPercent;
        double weakCutoff = mhcClass == MhcClass.ClassI
            ? ClassIWeakBinderRankPercent
            : ClassIIWeakBinderRankPercent;

        if (percentRank < strongCutoff)
        {
            return BindingStrength.Strong;
        }

        return percentRank < weakCutoff ? BindingStrength.Weak : BindingStrength.NonBinder;
    }

    /// <summary>
    /// Determines whether <paramref name="length"/> is a valid presented-peptide length for the given MHC
    /// class: class I 8–14 (the NetMHCpan-4.1 class I peptide window — Reynisson et al. 2020, <i>Nucleic Acids
    /// Res.</i> 48(W1):W449–W454; matching <see cref="MhcClassIMinPeptideLength"/>/<see
    /// cref="MhcClassIMaxPeptideLength"/>), class II 13–25 (IEDB MHC class II tool description: peptides binding
    /// MHC class II "typically range between 13 and 25 amino acids long" — a typical range, not a hard limit of
    /// the predictors: NetMHCIIpan-4.0 accepts peptides of any length, so this gate is a presentability policy).
    /// Both bounds are inclusive.
    /// </summary>
    /// <param name="length">Peptide length (residue count).</param>
    /// <param name="mhcClass">MHC class selecting the accepted length range.</param>
    /// <returns><see langword="true"/> iff <paramref name="length"/> is within the class's accepted range.</returns>
    public static bool IsValidPeptideLength(int length, MhcClass mhcClass)
    {
        return mhcClass == MhcClass.ClassI
            ? length >= MhcClassIMinPeptideLength && length <= MhcClassIMaxPeptideLength
            : length >= MhcClassIIMinPeptideLength && length <= MhcClassIIMaxPeptideLength;
    }

    /// <summary>
    /// Classifies a candidate peptide–MHC pair end-to-end: a peptide whose length is not valid for the MHC
    /// class is not a presentable candidate and is classified <see cref="BindingStrength.NonBinder"/>
    /// regardless of affinity; otherwise the supplied IC50 is classified by
    /// <see cref="ClassifyBindingAffinity(double)"/>. Thin convenience wrapper over the length gate
    /// (<see cref="IsValidPeptideLength(int, MhcClass)"/>) and the affinity classifier.
    /// </summary>
    /// <param name="peptideLength">Peptide length (residue count).</param>
    /// <param name="ic50Nm">Caller-supplied predicted IC50 in nM (must be &gt; 0).</param>
    /// <param name="mhcClass">MHC class.</param>
    /// <returns>The binding-strength category, or <see cref="BindingStrength.NonBinder"/> for invalid length.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="ic50Nm"/> is not finite and &gt; 0.</exception>
    public static BindingStrength ClassifyMhcBinding(int peptideLength, double ic50Nm, MhcClass mhcClass)
    {
        if (!IsValidPeptideLength(peptideLength, mhcClass))
        {
            return BindingStrength.NonBinder;
        }

        return ClassifyBindingAffinity(ic50Nm);
    }

    #endregion


    #region Matrix-based pMHC binding prediction (ONCO-MHC-001)

    /// <summary>
    /// Scoring convention for a position-specific peptide–MHC binding matrix. Selects how a per-residue
    /// matrix is combined into a prediction and what the prediction means.
    /// </summary>
    public enum PmhcScoringMethod
    {
        /// <summary>
        /// BIMAS / Parker et al. (1994) "stabilized matrix" convention: the prediction is the
        /// <b>product</b> of the position-specific coefficients times a final constant, and (for HLA-A2) it
        /// estimates the <b>half-time of dissociation</b> (T½, arbitrary BIMAS units) of the HLA–peptide
        /// complex at 37 °C, pH 6.5. Higher T½ = stronger binder. Source: BIMAS HLA peptide-motif-search
        /// scoring documentation; Parker, Bednarek &amp; Coligan (1994), <i>J. Immunol.</i> 152(1):163–175.
        /// </summary>
        BimasHalfLife,

        /// <summary>
        /// SMM (Peters &amp; Sette 2005) / IEDB convention: the prediction is the <b>sum</b> of the
        /// position-specific values plus an intercept (offset), which is <c>log10(IC50 in nM)</c>; the IC50
        /// is <c>10^score</c>. Lower IC50 = stronger binder. Source: Peters &amp; Sette (2005), <i>BMC
        /// Bioinformatics</i> 6:132 ("log(IC50) values should be used" as the fitted target of the additive
        /// model); IEDB <c>mhc_i</c> reference implementation (<c>SMMMatrix.predict_peptide_list</c>:
        /// <c>score = offset + Σ mat[aa][pos]</c>, <c>IC50 = math.pow(10, score)</c>, unit "IC50 (nM)").
        /// The <c>50000^(1 − score)</c> "log50k" transform belongs to the neural-network predictors
        /// (NetMHC / MHCflurry), not to SMM matrices.
        /// </summary>
        SmmIc50
    }

    /// <summary>
    /// A position-specific scoring matrix (PSSM) for peptide–MHC binding: one per-position row mapping each
    /// amino-acid residue (single-letter code) to a numeric value, plus a single scalar
    /// <see cref="FinalConstant"/>. The interpretation of the values and the constant depends on the
    /// <see cref="PmhcScoringMethod"/> used to score with it:
    /// <list type="bullet">
    /// <item><description><see cref="PmhcScoringMethod.BimasHalfLife"/>: each value is a multiplicative
    /// coefficient (default 1.0 ≡ neutral), and <see cref="FinalConstant"/> is the BIMAS per-allele final
    /// multiplier; the score is their product (Parker 1994 / BIMAS).</description></item>
    /// <item><description><see cref="PmhcScoringMethod.SmmIc50"/>: each value is an additive log10(IC50 nM)
    /// contribution (default 0.0 ≡ neutral), and <see cref="FinalConstant"/> is the SMM intercept (offset);
    /// the score is their sum (Peters &amp; Sette 2005; IEDB SMM).</description></item>
    /// </list>
    /// <para>
    /// <b>Where the values come from.</b>
    /// <list type="bullet">
    /// <item><description><b>BIMAS (bundled).</b> The 41 BIMAS HLA class I coefficient tables of Parker, Bednarek &amp;
    /// Coligan (1994) — 8-mer and 9-mer tables for 33 alleles (HLA-A: 9, HLA-B: 20, HLA-C: 4), as redistributed by
    /// epytope 4.0.1 (BSD-3-Clause; <c>Resources/BIMAS_NOTICE.txt</c>) — are embedded and returned by
    /// <see cref="LoadBundledBimasMatrix"/> (the allele list: <see cref="GetBundledBimasAlleles"/>). Not bundled:
    /// the BIMAS 10-mer tables (the epytope copy has none and the NIH server could not be reached to obtain them),
    /// and any allele outside the 41 tables.</description></item>
    /// <item><description><b>IEDB SMM / SMMPMBEC (not bundled).</b> The IEDB MHC-I package ships its matrices under the
    /// Non-Profit Open Software License 3.0, a copyleft licence (section 1(c): copies of the Original Work and of
    /// Derivative Works that are distributed "shall be licensed under this Non-Profit Open Software License"); whether
    /// such a data set may enter this MIT-licensed assembly is an owner decision, so the matrices are not embedded.
    /// The loader <see cref="LoadIedbSmmMatrix"/> reads the IEDB text layout, and
    /// <c>tools/review/oracles/B26/iedb_smm_dump.py</c> writes that layout from the user's own copy of the package.</description></item>
    /// <item><description><b>Anything else</b> (another allele, another length, a re-trained matrix): the generic text loader
    /// <see cref="LoadScoringMatrix(IEnumerable{string})"/>; the caller supplies the values under their own licence.</description></item>
    /// </list>
    /// This is not the trained NetMHCpan-4.1 / MHCflurry predictor (for MHCflurry see
    /// <see cref="MhcflurryAffinityPredictor"/>) (ONCO-MHC-001).
    /// </para>
    /// </summary>
    /// <param name="Rows">Per-position residue→value maps; <c>Rows[i]</c> is position <c>i</c> (0-based).</param>
    /// <param name="FinalConstant">The BIMAS final multiplier (product convention) or SMM intercept (sum convention).</param>
    public readonly record struct PmhcScoringMatrix(
        IReadOnlyList<IReadOnlyDictionary<char, double>> Rows,
        double FinalConstant);

    /// <summary>
    /// Base of the logarithm in which an SMM matrix prediction is expressed: the additive score is
    /// <c>log10(IC50 in nM)</c>, so <c>IC50 = 10^score</c>. Source: IEDB <c>mhc_i</c> reference implementation
    /// (<c>seqpredictor.py</c>, <c>SMMMatrix.predict_peptide_list</c>: <c>score=math.pow(10,score)</c>, unit
    /// "IC50 (nM)"); Peters &amp; Sette (2005), <i>BMC Bioinformatics</i> 6:132 — the additive model is fitted to
    /// log(IC50) values. (Not the NN "log50k" scale, <c>50000^(1 − x)</c>, used by NetMHC/MHCflurry.)
    /// </summary>
    public const double SmmLogBase = 10.0;

    /// <summary>
    /// Default neutral BIMAS coefficient: an amino acid "not known to make either a favorable or unfavorable
    /// contribution" has a coefficient of exactly 1.0 (multiplicative identity). Source: BIMAS scoring
    /// documentation — ambiguous/unlisted residues "given a coefficient of 1.00 … leaves the score unchanged".
    /// </summary>
    private const double BimasNeutralCoefficient = 1.0;

    /// <summary>
    /// Default neutral SMM contribution: 0.0 (additive identity), so an unlisted residue does not move the
    /// log10(IC50) score. Source: SMM is an additive position-specific model (Peters &amp; Sette 2005).
    /// </summary>
    private const double SmmNeutralContribution = 0.0;

    /// <summary>
    /// Loads a caller-supplied position-specific peptide–MHC scoring matrix from text rows, using the BIMAS
    /// (product) convention for the default constant — equivalent to
    /// <see cref="LoadScoringMatrix(IEnumerable{string}, PmhcScoringMethod)"/> with
    /// <see cref="PmhcScoringMethod.BimasHalfLife"/>. Use that overload with
    /// <see cref="PmhcScoringMethod.SmmIc50"/> for an additive SMM matrix without an explicit <c>CONST</c>.
    /// </summary>
    /// <param name="lines">Matrix text lines: optional <c>CONST=…</c> plus one line per position.</param>
    /// <returns>The parsed scoring matrix.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="lines"/> is null.</exception>
    /// <exception cref="FormatException">A token is malformed or a value is non-numeric.</exception>
    public static PmhcScoringMatrix LoadScoringMatrix(IEnumerable<string> lines)
        => LoadScoringMatrix(lines, PmhcScoringMethod.BimasHalfLife);

    /// <summary>
    /// Loads a caller-supplied position-specific peptide–MHC scoring matrix from text rows. Each non-blank,
    /// non-comment line is one matrix position and lists residue values as whitespace- or comma-separated
    /// <c>RESIDUE=VALUE</c> tokens (e.g. <c>L=2.5 M=1.8 V=1.1</c>). A <c>CONST=VALUE</c> token (conventionally on a
    /// line of its own; the bare form <c>CONST VALUE</c> without <c>=</c> is NOT accepted) sets
    /// <see cref="PmhcScoringMatrix.FinalConstant"/>; a line holding only a <c>CONST</c> token is not a position.
    /// Lines beginning with <c>#</c> are comments. Residues are upper-cased.
    /// <para>
    /// When no <c>CONST</c> token is given, <see cref="PmhcScoringMatrix.FinalConstant"/> is the identity of
    /// the chosen convention: <c>1.0</c> for <see cref="PmhcScoringMethod.BimasHalfLife"/> (multiplicative
    /// identity — the product is unscaled) and <c>0.0</c> for <see cref="PmhcScoringMethod.SmmIc50"/> (additive
    /// identity — no intercept; a default of 1.0 would shift every SMM log10(IC50) by one unit, i.e. multiply
    /// every predicted IC50 by 10).
    /// </para>
    /// <para>
    /// <b>Provenance.</b> This loader reads the library's own <c>RESIDUE=VALUE</c> rows and supplies no values. The bundled
    /// BIMAS tables are obtained with <see cref="LoadBundledBimasMatrix"/> (no loader call needed); IEDB SMM matrix files
    /// are read directly by <see cref="LoadIedbSmmMatrix"/>; use this loader for a table the library does not ship
    /// (another allele or length, a re-trained matrix) — see <see cref="PmhcScoringMatrix"/>.
    /// </para>
    /// </summary>
    /// <param name="lines">Matrix text lines: optional <c>CONST=…</c> plus one line per position.</param>
    /// <param name="method">Scoring convention that selects the default constant when no <c>CONST</c> is given.</param>
    /// <returns>The parsed scoring matrix.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="lines"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="method"/> is not a defined value.</exception>
    /// <exception cref="FormatException">A token is malformed or a value is non-numeric.</exception>
    public static PmhcScoringMatrix LoadScoringMatrix(IEnumerable<string> lines, PmhcScoringMethod method)
    {
        ArgumentNullException.ThrowIfNull(lines);

        // Identity element of the convention: product → 1.0 (BIMAS), sum → 0.0 (SMM intercept).
        double finalConstant = method switch
        {
            PmhcScoringMethod.BimasHalfLife => BimasNeutralCoefficient,
            PmhcScoringMethod.SmmIc50 => SmmNeutralContribution,
            _ => throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown scoring method."),
        };

        var rows = new List<IReadOnlyDictionary<char, double>>();

        foreach (string raw in lines)
        {
            if (string.IsNullOrWhiteSpace(raw))
            {
                continue;
            }

            string line = raw.Trim();
            if (line.StartsWith('#'))
            {
                continue;
            }

            string[] tokens = line.Split(new[] { ' ', '\t', ',' }, StringSplitOptions.RemoveEmptyEntries);
            var row = new Dictionary<char, double>(tokens.Length);
            foreach (string token in tokens)
            {
                int eq = token.IndexOf('=');
                if (eq < 0)
                {
                    throw new FormatException($"Malformed matrix token '{token}': expected RESIDUE=VALUE or CONST=VALUE.");
                }

                string keyPart = token[..eq];
                string valuePart = token[(eq + 1)..];

                if (!double.TryParse(valuePart, System.Globalization.NumberStyles.Float,
                        System.Globalization.CultureInfo.InvariantCulture, out double value))
                {
                    throw new FormatException($"Non-numeric value in token '{token}'.");
                }

                if (string.Equals(keyPart, "CONST", StringComparison.OrdinalIgnoreCase))
                {
                    finalConstant = value;
                    continue;
                }

                if (keyPart.Length != 1)
                {
                    throw new FormatException($"Residue key '{keyPart}' must be a single amino-acid letter.");
                }

                row[char.ToUpperInvariant(keyPart[0])] = value;
            }

            if (row.Count > 0)
            {
                rows.Add(row);
            }
        }

        return new PmhcScoringMatrix(rows, finalConstant);
    }

    /// <summary>The 20 standard amino-acid one-letter codes an IEDB SMM matrix file lists (one row each).</summary>
    private const string IedbSmmResidues = "ACDEFGHIKLMNPQRSTVWY";

    /// <summary>
    /// Loads an <b>IEDB SMM</b> scoring-matrix text file (the stabilized-matrix-method files of Peters &amp; Sette
    /// 2005 / IEDB <c>mhc_i</c>, also used for SMMPMBEC): a header line <c>NumCols: L</c> (the peptide length),
    /// then 20 lines <c>AA v₁ … v_L</c> (one per standard amino acid, one value per position), then the matrix
    /// intercept (offset) as a bare number — or as an <c>Intercept v</c> row, the form of IEDB's matrix source
    /// tables. The result scores with <see cref="PredictIc50Smm"/>: <c>IC50 = 10^(offset + Σ_i M[peptide_i][i])</c>.
    /// Source: IEDB <c>mhc_i</c> <c>seqpredictor.py</c> <c>SMMMatrix.load_text_file</c> /
    /// <c>predict_peptide_list</c>; the EpitopePrediction R package reads the same layout.
    /// <para>
    /// The matrix values are NOT embedded in this library: the IEDB package carries them under the Non-Profit Open
    /// Software License 3.0 (copyleft), which is an owner decision for an MIT-licensed assembly (see
    /// <see cref="PmhcScoringMatrix"/>). The caller provides the file content, e.g. written by
    /// <c>tools/review/oracles/B26/iedb_smm_dump.py</c> from the user's own copy of the IEDB package. Parsing is strict:
    /// a missing/duplicate/unknown residue row, a wrong value count, a non-numeric value or a missing intercept is a
    /// <see cref="FormatException"/>.
    /// </para>
    /// </summary>
    /// <param name="lines">The lines of an IEDB SMM matrix file (blank lines are ignored).</param>
    /// <returns>A matrix with one row per peptide position (residue → additive log10(IC50) contribution) and
    /// <see cref="PmhcScoringMatrix.FinalConstant"/> = the intercept.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="lines"/> is null.</exception>
    /// <exception cref="FormatException">The text does not follow the IEDB SMM matrix layout.</exception>
    public static PmhcScoringMatrix LoadIedbSmmMatrix(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);

        var content = new List<string[]>();
        foreach (string? raw in lines)
        {
            if (!string.IsNullOrWhiteSpace(raw))
            {
                content.Add(raw.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries));
            }
        }

        if (content.Count == 0 || content[0].Length < 2
            || !int.TryParse(content[0][1], System.Globalization.NumberStyles.None,
                System.Globalization.CultureInfo.InvariantCulture, out int length) || length < 1)
        {
            throw new FormatException("IEDB SMM matrix: the first line must be a header such as 'NumCols: 9'.");
        }

        if (content.Count != 1 + IedbSmmResidues.Length + 1)
        {
            throw new FormatException(
                $"IEDB SMM matrix: expected 1 header + {IedbSmmResidues.Length} residue rows + 1 intercept line, " +
                $"got {content.Count} non-blank lines.");
        }

        var rows = new Dictionary<char, double>[length];
        for (int i = 0; i < length; i++)
        {
            rows[i] = new Dictionary<char, double>(IedbSmmResidues.Length);
        }

        for (int r = 1; r <= IedbSmmResidues.Length; r++)
        {
            string[] tokens = content[r];
            if (tokens[0].Length != 1 || IedbSmmResidues.IndexOf(char.ToUpperInvariant(tokens[0][0])) < 0)
            {
                throw new FormatException($"IEDB SMM matrix: row key '{tokens[0]}' is not a standard amino-acid letter.");
            }

            char residue = char.ToUpperInvariant(tokens[0][0]);
            if (rows[0].ContainsKey(residue))
            {
                throw new FormatException($"IEDB SMM matrix: residue '{residue}' is listed twice.");
            }

            if (tokens.Length != length + 1)
            {
                throw new FormatException(
                    $"IEDB SMM matrix: row '{residue}' has {tokens.Length - 1} values, expected {length}.");
            }

            for (int pos = 0; pos < length; pos++)
            {
                rows[pos][residue] = ParseSmmNumber(tokens[pos + 1]);
            }
        }

        string[] last = content[^1];
        double intercept;
        if (last.Length == 1)
        {
            intercept = ParseSmmNumber(last[0]);
        }
        else if (last.Length == 2 && string.Equals(last[0], "Intercept", StringComparison.OrdinalIgnoreCase))
        {
            intercept = ParseSmmNumber(last[1]);
        }
        else
        {
            throw new FormatException("IEDB SMM matrix: the last line must be the intercept (a number or 'Intercept <number>').");
        }

        return new PmhcScoringMatrix(rows, intercept);
    }

    private static double ParseSmmNumber(string token)
    {
        if (!double.TryParse(token, System.Globalization.NumberStyles.Float,
                System.Globalization.CultureInfo.InvariantCulture, out double value) || !double.IsFinite(value))
        {
            throw new FormatException($"IEDB SMM matrix: '{token}' is not a finite number.");
        }

        return value;
    }

    /// <summary>
    /// Predicts the BIMAS half-time of dissociation (T½) of a peptide–MHC complex as the
    /// <b>product</b> of the position-specific coefficients times the matrix's final constant:
    /// <c>T½ = FinalConstant · ∏_i matrix.Rows[i][peptide[i]]</c>. A residue absent from a position's row
    /// contributes the neutral coefficient 1.0 (no effect), exactly as BIMAS treats ambiguous residues.
    /// Source: BIMAS scoring documentation — "The initial (running) score is set to 1.0 … the running score
    /// is then multiplied by the coefficient for that amino acid type, at that position … The resulting
    /// running score is multiplied by a final constant to yield an estimate of the half time of
    /// disassociation"; Parker, Bednarek &amp; Coligan (1994), <i>J. Immunol.</i> 152(1):163–175 ("calculated
    /// by multiplying together the corresponding coefficients").
    /// </summary>
    /// <param name="peptide">The peptide; its length must equal <c>matrix.Rows.Count</c>.</param>
    /// <param name="matrix">A BIMAS-convention coefficient matrix: a bundled table (<see cref="LoadBundledBimasMatrix"/>) or a caller-supplied one (<see cref="LoadScoringMatrix(IEnumerable{string})"/>; see <see cref="PmhcScoringMatrix"/>).</param>
    /// <returns>The predicted half-time of dissociation (BIMAS units; higher = stronger binding).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="peptide"/> is null.</exception>
    /// <exception cref="ArgumentException">The matrix has no rows, or the peptide length ≠ row count.</exception>
    public static double PredictBindingHalfLifeBimas(string peptide, PmhcScoringMatrix matrix)
    {
        ArgumentNullException.ThrowIfNull(peptide);
        ValidateMatrixAgainstPeptide(peptide, matrix);

        // Matrix score (the bundled BIMAS 8/9-mer tables or a caller-supplied matrix) — not the trained
        // NetMHCpan/MHCflurry predictor, and nothing beyond the bundled tables. Strict mode throws; Moderate/Permissive allow it.
        Seqeron.Genomics.Core.LimitationPolicy.Enforce("ONCO-MHC-001");

        double score = 1.0; // BIMAS: "The initial (running) score is set to 1.0."
        for (int i = 0; i < peptide.Length; i++)
        {
            char residue = char.ToUpperInvariant(peptide[i]);
            double coefficient = matrix.Rows[i].TryGetValue(residue, out double c) ? c : BimasNeutralCoefficient;
            score *= coefficient;
        }

        return score * matrix.FinalConstant;
    }

    /// <summary>
    /// Predicts the IC50 (nM) of a peptide–MHC pair under the SMM / IEDB convention: the score is the
    /// <b>sum</b> of the position-specific values plus the matrix intercept (offset) and is the base-10
    /// logarithm of the IC50 in nM, so <c>IC50 = 10^score</c> (<see cref="SmmLogBase"/>). A residue absent from
    /// a position's row contributes 0 (no effect; IEDB's own tool rejects non-standard residues instead).
    /// Source: IEDB <c>mhc_i</c> reference implementation (<c>seqpredictor.py</c>, <c>SMMMatrix</c>:
    /// <c>score = offset + Σ mat[aa][pos]</c>, <c>IC50 = math.pow(10, score)</c>, unit "IC50 (nM)"); Peters &amp;
    /// Sette (2005), <i>BMC Bioinformatics</i> 6:132 (SMM is an additive position-specific model whose
    /// predictions are sums, "log(IC50) values should be used" as the fitted target). Verified against the
    /// IEDB HLA-A*02:01 9-mer SMM matrix: SLYNTVATL 50.946 nM, SYFPEITHI 2931.64 nM, GILGFVFTL 48.653 nM
    /// (identical to the IEDB web API, 50.95 / 2931.64 / 48.65). Not the neural-network "log50k" transform
    /// <c>50000^(1 − x)</c> of NetMHC/MHCflurry.
    /// </summary>
    /// <param name="peptide">The peptide; its length must equal <c>matrix.Rows.Count</c>.</param>
    /// <param name="matrix">A caller-supplied SMM-convention matrix (values = additive log10(IC50 nM) contributions; <see cref="PmhcScoringMatrix.FinalConstant"/> = intercept; e.g. from <see cref="LoadIedbSmmMatrix"/>).</param>
    /// <returns>The predicted IC50 in nM (lower = stronger binding).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="peptide"/> is null.</exception>
    /// <exception cref="ArgumentException">The matrix has no rows, or the peptide length ≠ row count.</exception>
    public static double PredictIc50Smm(string peptide, PmhcScoringMatrix matrix)
    {
        ArgumentNullException.ThrowIfNull(peptide);
        ValidateMatrixAgainstPeptide(peptide, matrix);

        // Matrix score from a caller-supplied SMM matrix (no SMM matrix is bundled) — not the trained
        // NetMHCpan/MHCflurry predictor. Strict mode throws; Moderate/Permissive allow it.
        Seqeron.Genomics.Core.LimitationPolicy.Enforce("ONCO-MHC-001");

        double score = matrix.FinalConstant; // SMM intercept.
        for (int i = 0; i < peptide.Length; i++)
        {
            char residue = char.ToUpperInvariant(peptide[i]);
            score += matrix.Rows[i].TryGetValue(residue, out double v) ? v : SmmNeutralContribution;
        }

        // IEDB SMM: the additive score is log10(IC50 nM) ⇒ IC50 = 10^score (seqpredictor.py: math.pow(10, score)).
        return Math.Pow(SmmLogBase, score);
    }

    /// <summary>
    /// End-to-end SMM prediction → classification: predicts the IC50 with <see cref="PredictIc50Smm"/> and
    /// classifies it into <see cref="BindingStrength"/> via the existing <see cref="ClassifyBindingAffinity"/>
    /// (strong &lt; 50 nM, weak &lt; 500 nM, else non-binder). This chains the matrix-based predictor into the
    /// established threshold classifier so prediction and classification compose end-to-end (ONCO-MHC-001).
    /// A score so large/small that <c>10^score</c> overflows/underflows to ∞/0 is not a finite positive IC50 and
    /// is rejected by <see cref="ClassifyBindingAffinity"/> (<see cref="ArgumentOutOfRangeException"/>).
    /// </summary>
    /// <param name="peptide">The peptide; length must equal <c>matrix.Rows.Count</c>.</param>
    /// <param name="matrix">A caller-supplied SMM-convention matrix.</param>
    /// <returns>A tuple of the predicted IC50 (nM) and its binding-strength category.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="peptide"/> is null.</exception>
    /// <exception cref="ArgumentException">The matrix has no rows, or the peptide length ≠ row count.</exception>
    public static (double Ic50Nm, BindingStrength Strength) PredictAndClassifySmm(
        string peptide, PmhcScoringMatrix matrix)
    {
        double ic50 = PredictIc50Smm(peptide, matrix);
        return (ic50, ClassifyBindingAffinity(ic50));
    }

    private static void ValidateMatrixAgainstPeptide(string peptide, PmhcScoringMatrix matrix)
    {
        if (matrix.Rows is null || matrix.Rows.Count == 0)
        {
            throw new ArgumentException("Scoring matrix has no position rows.", nameof(matrix));
        }

        if (peptide.Length != matrix.Rows.Count)
        {
            throw new ArgumentException(
                $"Peptide length {peptide.Length} does not match the matrix position count {matrix.Rows.Count}.",
                nameof(peptide));
        }
    }

    #endregion

    #region Bundled BIMAS coefficient tables (ONCO-MHC-001)

    /// <summary>
    /// One allele of the bundled BIMAS table set and the peptide lengths for which a table is bundled.
    /// </summary>
    /// <param name="Allele">Allele label in the IEDB style, e.g. <c>HLA-A*02:01</c> (see <see cref="GetBundledBimasAlleles"/>
    /// for the two labels that are not standard two-field alleles).</param>
    /// <param name="Lengths">Ascending peptide lengths (8 and/or 9) with a bundled table.</param>
    public readonly record struct BundledBimasAllele(string Allele, IReadOnlyList<int> Lengths);

    private const string BimasResourceName = "Seqeron.Genomics.Oncology.Resources.bimas_hla_class1.tsv";

    /// <summary>The peptide lengths the bundled BIMAS tables cover (8- and 9-mers).</summary>
    private const string BundledBimasLengthsText = "8 and 9";

    private sealed record BimasTableSet(
        IReadOnlyDictionary<(string Allele, int Length), PmhcScoringMatrix> Matrices,
        IReadOnlyList<BundledBimasAllele> Alleles);

    private static readonly Lazy<BimasTableSet> BimasTables = new(LoadBimasTables);

    [System.Text.RegularExpressions.GeneratedRegex(
        @"^(?:HLA[-_]?)?(?<locus>A|B|C|CW)[*_]?(?<f1>\d{2})(?::?(?<f2>\d{2}))?(?::\d+)*$",
        System.Text.RegularExpressions.RegexOptions.IgnoreCase | System.Text.RegularExpressions.RegexOptions.CultureInvariant)]
    private static partial System.Text.RegularExpressions.Regex BimasAlleleRegex();

    /// <summary>
    /// Lists the alleles of the bundled BIMAS coefficient tables (see <see cref="LoadBundledBimasMatrix"/>) with the
    /// peptide lengths available for each: 41 tables for 33 alleles (HLA-A 9, HLA-B 20, HLA-C 4), 9-mer tables for all
    /// and 8-mer tables for 8 of them. Ordered by allele label (ordinal). Two labels are not standard two-field
    /// alleles and are kept as epytope names them, for traceability: <c>HLA-B*40</c> is the BIMAS "B 40" table
    /// (a different 9-mer table from <c>HLA-B*40:01</c>), and <c>HLA-B*04:01</c> is epytope's label for a table
    /// whose allele name is not a valid IMGT/HLA allele (no B*04 group exists; the NIH server's own label could not be
    /// opened). Source: Parker, Bednarek &amp; Coligan (1994), <i>J. Immunol.</i> 152(1):163–175; BIMAS
    /// (https://www-bimas.cit.nih.gov/molbio/hla_bind/) as redistributed by epytope 4.0.1 (BSD-3-Clause,
    /// <c>Resources/BIMAS_NOTICE.txt</c>).
    /// </summary>
    /// <returns>A read-only list, one entry per allele.</returns>
    public static IReadOnlyList<BundledBimasAllele> GetBundledBimasAlleles() => BimasTables.Value.Alleles;

    /// <summary>
    /// Returns the bundled BIMAS coefficient table of an HLA class I allele for 8- or 9-mer peptides, in the
    /// <see cref="PmhcScoringMethod.BimasHalfLife"/> convention: <c>Rows[i]</c> maps each of the 20 standard residues to its
    /// multiplicative coefficient at position <c>i + 1</c> (0-based <c>i</c>, as the position numbering of Parker et al.),
    /// and <see cref="PmhcScoringMatrix.FinalConstant"/> is the table's final constant, so that
    /// <see cref="PredictBindingHalfLifeBimas"/> returns the BIMAS estimate of the half-time of dissociation (arbitrary
    /// scale, minutes) of the peptide–HLA complex. The coefficients are the BIMAS values to two significant digits (for
    /// HLA-A*02:01 9-mers, position 2: L 72, M 52, I 9.9, V 6.3, Q 7.3; position 9: V 14, L 4.3, I 2.1, T 1.5; constant
    /// 0.069).
    /// <para>
    /// Only the 41 tables of the epytope 4.0.1 copy of BIMAS (8- and 9-mers; <see cref="GetBundledBimasAlleles"/>) are
    /// bundled. BIMAS 10-mer tables and every allele outside that list are not available here (the NIH server could not
    /// be reached from the build environment, and no other source of those tables was obtainable): use
    /// <see cref="LoadScoringMatrix(IEnumerable{string})"/> with your own table.
    /// </para>
    /// <para>
    /// The allele is normalised before the lookup: <c>HLA-A*02:01</c>, <c>A*02:01</c>, <c>HLA-A0201</c>, <c>HLA-A*0201</c>,
    /// <c>A_0201</c> (BIMAS style), <c>HLA-A*02:01:01</c> (fields beyond the second are ignored) and lower-case spellings
    /// are the same allele; <c>Cw</c> is accepted for <c>C</c>. A two-digit allele (<c>HLA-B*40</c>) names the
    /// group-level BIMAS table of that name, not <c>HLA-B*40:01</c>.
    /// </para>
    /// <para>
    /// The returned matrix is immutable and shared between calls (the parse is done once, thread-safely).
    /// </para>
    /// </summary>
    /// <param name="allele">The allele, in any of the spellings above.</param>
    /// <param name="peptideLength">8 or 9.</param>
    /// <returns>The coefficient matrix of the allele for that peptide length.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="allele"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="peptideLength"/> is not 8 or 9, the allele is not one of the
    /// bundled alleles, or the allele has no table of that length; the message names the supported set.</exception>
    public static PmhcScoringMatrix LoadBundledBimasMatrix(string allele, int peptideLength)
    {
        ArgumentNullException.ThrowIfNull(allele);

        BimasTableSet set = BimasTables.Value;
        if (peptideLength != 8 && peptideLength != 9)
        {
            throw new ArgumentException(
                $"BIMAS tables are bundled for peptide lengths {BundledBimasLengthsText} only (got {peptideLength}).",
                nameof(peptideLength));
        }

        if (!TryNormalizeBimasAllele(allele, out string key))
        {
            throw new ArgumentException(
                $"'{allele}' is not a recognisable HLA class I allele (expected e.g. 'HLA-A*02:01'). Bundled BIMAS alleles: {DescribeBundledBimas(set)}.",
                nameof(allele));
        }

        if (set.Matrices.TryGetValue((key, peptideLength), out PmhcScoringMatrix matrix))
        {
            return matrix;
        }

        BundledBimasAllele? known = null;
        foreach (BundledBimasAllele a in set.Alleles)
        {
            if (a.Allele == key)
            {
                known = a;
                break;
            }
        }

        if (known is null)
        {
            throw new ArgumentException(
                $"No bundled BIMAS table for allele '{key}'. Bundled BIMAS alleles: {DescribeBundledBimas(set)}.",
                nameof(allele));
        }

        throw new ArgumentException(
            $"The bundled BIMAS tables of '{key}' cover peptide length(s) {string.Join(", ", known.Value.Lengths)}, not {peptideLength}.",
            nameof(peptideLength));
    }

    private static string DescribeBundledBimas(BimasTableSet set)
    {
        var parts = new List<string>(set.Alleles.Count);
        foreach (BundledBimasAllele a in set.Alleles)
        {
            parts.Add($"{a.Allele} ({string.Join("/", a.Lengths)})");
        }

        return string.Join(", ", parts);
    }

    /// <summary>
    /// Normalises an HLA class I allele spelling to the label used in the bundled BIMAS set (<c>HLA-A*02:01</c>;
    /// two-digit group names <c>HLA-B*40</c>). No lookup is done here.
    /// </summary>
    private static bool TryNormalizeBimasAllele(string allele, out string key)
    {
        key = string.Empty;
        System.Text.RegularExpressions.Match m = BimasAlleleRegex().Match(allele.Trim());
        if (!m.Success)
        {
            return false;
        }

        string locus = m.Groups["locus"].Value.ToUpperInvariant() == "CW" ? "C" : m.Groups["locus"].Value.ToUpperInvariant();
        key = m.Groups["f2"].Success
            ? $"HLA-{locus}*{m.Groups["f1"].Value}:{m.Groups["f2"].Value}"
            : $"HLA-{locus}*{m.Groups["f1"].Value}";
        return true;
    }

    /// <summary>
    /// Parses the embedded <c>bimas_hla_class1.tsv</c> (columns allele, length, position, residue, coefficient; position 0
    /// with residue <c>CONST</c> is the final constant; <c>#</c> lines are comments) into immutable matrices. The parse is
    /// strict: a malformed row, a duplicate or a table without all 20 residues at every position and a constant is a
    /// corrupted resource (<see cref="InvalidOperationException"/>).
    /// </summary>
    private static BimasTableSet LoadBimasTables()
    {
        var asm = typeof(OncologyAnalyzer).Assembly;
        using Stream stream = asm.GetManifestResourceStream(BimasResourceName)
            ?? throw new InvalidOperationException($"Bundled BIMAS resource '{BimasResourceName}' was not found.");
        using var reader = new StreamReader(stream);

        var building = new Dictionary<(string Allele, int Length), (Dictionary<char, double>[] Rows, double? Constant)>();
        bool headerSeen = false;
        int lineNumber = 0;
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            lineNumber++;
            if (line.Length == 0 || line[0] == '#')
            {
                continue;
            }

            string[] f = line.Split('\t');
            if (!headerSeen)
            {
                headerSeen = true;
                if (f[0] == "allele")
                {
                    continue;
                }
            }

            if (f.Length != 5
                || !int.TryParse(f[1], System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out int length)
                || length < 1
                || !int.TryParse(f[2], System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out int position)
                || position > length
                || !double.TryParse(f[4], System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out double coefficient)
                || !double.IsFinite(coefficient) || coefficient <= 0)
            {
                throw new InvalidOperationException($"Bundled BIMAS resource: malformed row at line {lineNumber}.");
            }

            if (!building.TryGetValue((f[0], length), out var table))
            {
                var rows = new Dictionary<char, double>[length];
                for (int i = 0; i < length; i++)
                {
                    rows[i] = new Dictionary<char, double>(IedbSmmResidues.Length);
                }

                table = (rows, null);
            }

            if (position == 0)
            {
                if (f[3] != "CONST" || table.Constant is not null)
                {
                    throw new InvalidOperationException($"Bundled BIMAS resource: bad or duplicate constant at line {lineNumber}.");
                }

                table.Constant = coefficient;
            }
            else
            {
                if (f[3].Length != 1 || IedbSmmResidues.IndexOf(f[3][0]) < 0 || !table.Rows[position - 1].TryAdd(f[3][0], coefficient))
                {
                    throw new InvalidOperationException($"Bundled BIMAS resource: bad or duplicate residue at line {lineNumber}.");
                }
            }

            building[(f[0], length)] = table;
        }

        var matrices = new Dictionary<(string Allele, int Length), PmhcScoringMatrix>(building.Count);
        var lengthsByAllele = new SortedDictionary<string, List<int>>(StringComparer.Ordinal);
        foreach (((string allele, int length), (Dictionary<char, double>[] rows, double? constant)) in building)
        {
            if (constant is null)
            {
                throw new InvalidOperationException($"Bundled BIMAS resource: table {allele}/{length} has no final constant.");
            }

            var readOnlyRows = new IReadOnlyDictionary<char, double>[length];
            for (int i = 0; i < length; i++)
            {
                if (rows[i].Count != IedbSmmResidues.Length)
                {
                    throw new InvalidOperationException(
                        $"Bundled BIMAS resource: table {allele}/{length} position {i + 1} lists {rows[i].Count} of {IedbSmmResidues.Length} residues.");
                }

                readOnlyRows[i] = new System.Collections.ObjectModel.ReadOnlyDictionary<char, double>(rows[i]);
            }

            matrices[(allele, length)] = new PmhcScoringMatrix(Array.AsReadOnly(readOnlyRows), constant.Value);
            if (!lengthsByAllele.TryGetValue(allele, out List<int>? lengths))
            {
                lengthsByAllele[allele] = lengths = new List<int>();
            }

            lengths.Add(length);
        }

        var alleles = new List<BundledBimasAllele>(lengthsByAllele.Count);
        foreach (KeyValuePair<string, List<int>> kv in lengthsByAllele)
        {
            kv.Value.Sort();
            alleles.Add(new BundledBimasAllele(kv.Key, Array.AsReadOnly(kv.Value.ToArray())));
        }

        return new BimasTableSet(matrices, alleles.AsReadOnly());
    }

    #endregion

}
