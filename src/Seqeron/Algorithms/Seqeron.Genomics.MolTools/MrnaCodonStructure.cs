using System.Globalization;
using System.Text;
using CodonUsageTable = Seqeron.Genomics.MolTools.CodonOptimizer.CodonUsageTable;

namespace Seqeron.Genomics.MolTools;

/// <summary>
/// Result of <see cref="MrnaCodonStructure.Design"/>: the coding sequence (RNA), its dangle-free minimum-free-energy structure
/// (dot-bracket), the energy, the codon-adaptation terms and the objective <c>Mfe - Lambda * SumLogAdaptiveness</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Protein">Upper-cased input protein (20 amino acids, optional trailing <c>*</c>).</param>
/// <param name="Sequence">Designed coding sequence, RNA (A/C/G/U), length 3 x |protein|.</param>
/// <param name="Structure">Dot-bracket structure of <paramref name="Sequence"/> (pseudoknot-free) whose energy is <paramref name="Mfe"/>.</param>
/// <param name="Mfe">Free energy of <paramref name="Structure"/> in kcal/mol under Turner 2004 without dangling ends (rounded to 0.01).</param>
/// <param name="Cai">Codon adaptation index: geometric mean of the relative adaptiveness over every codon including Met, Trp and the stop codon (Zhang eq. 3).</param>
/// <param name="SumLogAdaptiveness">Sum over the codons of ln w(codon), w = frequency / frequency of the most frequent synonymous codon.</param>
/// <param name="Objective"><c>Mfe - Lambda * SumLogAdaptiveness</c> (Zhang eq. 5); for an infinite lambda the lexicographic optimum is reported and the value is <c>Mfe</c>.</param>
/// <param name="Lambda">The weight of the codon-adaptation term (0 = stability only).</param>
/// <param name="BeamSize">The beam size, or <see langword="null"/> for the exact search.</param>
public sealed record JointDesignResult(
    string Protein,
    string Sequence,
    string Structure,
    double Mfe,
    double Cai,
    double SumLogAdaptiveness,
    double Objective,
    double Lambda,
    int? BeamSize);

/// <summary>
/// Joint optimisation of codon choice and mRNA secondary structure for a coding sequence, the LinearDesign class of algorithms
/// (Zhang et al. 2023, Nature 621:396, doi:10.1038/s41586-023-06127-z): the synonymous codings of a protein form a lattice (a
/// deterministic automaton, at most two states per position); Zuker-style minimum-free-energy folding is run over that lattice
/// ("lattice parsing"), so the codon sequence and its structure are found together, minimising
/// <c>MFE(r) - lambda * sum ln w(codon)</c> (eq. 5; <c>w = frequency / frequency of the most frequent synonymous codon</c>, CAI =
/// exp(mean ln w), eq. 3). The energy model is Turner 2004 <b>without dangling ends</b> (ViennaRNA <c>dangles = 0</c>), as in the
/// paper. The search is exact (<c>beamSize = null</c>) or beam-pruned (Supplementary Fig. 3-4: top-b items per right end).
/// </summary>
/// <remarks>
/// <para>Research-grade, alpha, not for clinical or diagnostic use. Coding region only (no UTRs, cap, tail or modified nucleotides).</para>
/// <para>
/// Clean-room implementation from the paper (Methods, Supplementary pseudocode) and the Turner 2004 parameters of this library; no
/// source of the LinearDesign program was used. The algorithm is the subject of a patent filing of its authors (LinearDesign README)
/// and the reference program is licensed for academic and research use only: this implementation is for research use.
/// </para>
/// <para>
/// Not implemented (BLOCKED, no source describes it): the paper's limit of 33 or more consecutive base pairs; alternative genetic
/// codes, adjacent-codon and restriction-site constraints, modified nucleotides (the paper's "Expressiveness" section).
/// Memory is quadratic (see <see cref="MaxDesignLength"/>).
/// </para>
/// </remarks>
public static class MrnaCodonStructure
{
    /// <summary>Longest coding sequence (nucleotides) the dense tables of a lattice design may use; longer inputs are refused (LIMITATIONS: MRNA-CODON-STRUCT-001).</summary>
    public const int MaxDesignLength = 4000;

    private const string AminoAcids = "ACDEFGHIKLMNPQRSTVWY";
    // Upper bound of (leader codings) x (sequence length)^3 for the leader step: about 10 minutes of refolding with the lattice folder.
    private const double MaxLeaderRefoldWork = 5e10;
    private const double TieBreakLambda = 1e-6;
    private const int LeaderCodons = 5; // 15 nt (Zhang Methods, "Additional design constraints" (a))

    private static readonly string[] AllCodons = BuildAllCodons();

    private static readonly IReadOnlyDictionary<string, char> StandardCode = GeneticCode.Standard.CodonTable;

    private static string[] BuildAllCodons()
    {
        const string b = "UCAG";
        var list = new List<string>(64);
        foreach (char x in b)
            foreach (char y in b)
                foreach (char z in b)
                    list.Add($"{x}{y}{z}");
        return [.. list];
    }

    // ------------------------------------------------------------------ public API

    /// <summary>
    /// Designs the coding sequence of <paramref name="protein"/> that minimises <c>MFE - lambda * sum ln w(codon)</c> over every
    /// synonymous coding (exact search) or over the beam-pruned search space, and returns the sequence with its structure.
    /// </summary>
    /// <param name="protein">One-letter protein, case-insensitive: 20 amino acids and optionally a trailing <c>*</c> (stop codon, scored like any codon).</param>
    /// <param name="table">Codon usage of the expression host: 64 RNA codons with positive frequencies; <c>w</c> is taken within the synonymous families of the standard genetic code (stop codons form a family).</param>
    /// <param name="lambda">Weight of the codon-adaptation term; 0 = minimum free energy only, large = codon-optimised, negative favours rare codons; <see cref="double.PositiveInfinity"/> = the max-CAI coding with the lowest MFE among them.</param>
    /// <param name="beamSize">Number of items kept per right end (Supplementary Fig. 3-4), or <see langword="null"/> for the exact search; the result of a beam search is never better than the exact one.</param>
    /// <param name="cancellationToken">Observed once per length class (exact) or per right end (beam).</param>
    /// <param name="leaderUnpaired">
    /// Apply the 5'-leader step of Zhang Methods ("Additional design constraints" (a)): design the coding sequence except its first 15 nt
    /// (5 codons), enumerate every synonymous coding of those codons, refold each concatenation and keep the one whose first 15 nt have the most
    /// unpaired positions (ties: lowest objective, then ordinal order of the sequence; refolding uses the dangle-free model).
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="protein"/> is null or <paramref name="table"/> is a default struct.</exception>
    /// <exception cref="ArgumentException">Empty protein, residue outside the 20 amino acids and <c>*</c>, internal <c>*</c>, a table that is not exactly the 64 codons with positive finite frequencies, or a sequence longer than <see cref="MaxDesignLength"/>.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="lambda"/> is NaN or negative infinity, or <paramref name="beamSize"/> is not positive.</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static JointDesignResult Design(
        string protein,
        CodonUsageTable table,
        double lambda = 0.0,
        int? beamSize = null,
        CancellationToken cancellationToken = default,
        bool leaderUnpaired = false)
    {
        ArgumentNullException.ThrowIfNull(protein);
        string prot = NormalizeProtein(protein, allowInternalStop: false);
        if (prot.Length == 0) throw new ArgumentException("The protein is empty.", nameof(protein));
        double[] lnW = LogAdaptiveness(table);
        if (double.IsNaN(lambda) || double.IsNegativeInfinity(lambda))
            throw new ArgumentOutOfRangeException(nameof(lambda), lambda, "lambda must be a finite number or +infinity.");
        if (beamSize is <= 0)
            throw new ArgumentOutOfRangeException(nameof(beamSize), beamSize, "The beam size must be positive (or null for the exact search).");
        if (3 * prot.Length > MaxDesignLength)
            throw new ArgumentException(
                $"The coding sequence ({3 * prot.Length} nt) exceeds the {MaxDesignLength} nt the dense lattice tables are measured for (quadratic memory; docs/Validation/LIMITATIONS.md, MRNA-CODON-STRUCT-001).",
                nameof(protein));

        bool infinite = double.IsPositiveInfinity(lambda);
        double effLambda = infinite ? 0.0 : lambda;
        // Tie policy (ASM-06): at lambda = 0 many codings share the minimum MFE and the objective does not say which to report; the
        // design uses a vanishing positive weight (TieBreakLambda, whose total effect stays below one energy step of 0.01 kcal/mol), i.e. among
        // the most stable codings it prefers the most codon-optimal one (the lambda -> 0+ limit). The reported Objective is exact for the sequence.
        double dpLambda = effLambda == 0.0 ? TieBreakLambda : effLambda;
        var families = prot.Select(r => Family(r, lnW, dpLambda, infinite)).ToList();

        string seq, structure;
        double mfeValue;
        if (leaderUnpaired)
        {
            CheckLeaderWork(prot, families);
            (seq, structure, mfeValue) = ApplyLeader(prot, families, lnW, dpLambda, infinite, beamSize ?? 0, cancellationToken);
        }
        else
        {
            (seq, structure, mfeValue) = DesignCore(families, beamSize ?? 0, cancellationToken);
        }

        double sum = SumLog(seq, lnW);
        double cai = Math.Exp(sum / (seq.Length / 3));
        double objective = infinite ? mfeValue : mfeValue - lambda * sum;
        return new JointDesignResult(prot, seq, structure, mfeValue, cai, sum, objective, lambda, beamSize);
    }

    /// <summary>
    /// Minimum free energy (kcal/mol, rounded to 0.01) of an RNA sequence under Turner 2004 <b>without dangling ends</b>
    /// (ViennaRNA <c>dangles = 0</c>; Zhang et al. 2023 Methods: dangling ends do not contribute in LinearDesign), composed from the public
    /// energy primitives of <see cref="RnaSecondaryStructure"/> (stack, bulge, interior and hairpin loops, multiloop constants, terminal
    /// AU/GU penalty). Differs from <see cref="RnaSecondaryStructure.CalculateMinimumFreeEnergy"/> (d2). Research-grade, alpha.
    /// </summary>
    /// <param name="rna">RNA (T read as U), case-insensitive; empty gives 0.</param>
    /// <param name="cancellationToken">Observed once per length class.</param>
    /// <exception cref="ArgumentNullException"><paramref name="rna"/> is null.</exception>
    /// <exception cref="ArgumentException">A character is not A, C, G, U or T.</exception>
    public static double CalculateMfeNoDangles(string rna, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(rna);
        if (rna.Length == 0) return 0.0;
        if (rna.Length > MrnaSequenceFold.MaxLength)
            throw new ArgumentException($"The sequence ({rna.Length} nt) exceeds the {MrnaSequenceFold.MaxLength} nt of the dense fold tables (docs/Validation/LIMITATIONS.md, MRNA-CODON-STRUCT-001).", nameof(rna));
        return MrnaSequenceFold.MinEnergyCenti(ToLetters(rna), cancellationToken) / 100.0 + 0.0;
    }

    /// <summary>
    /// The design objective of a given coding sequence: <c>CalculateMfeNoDangles(cds) - lambda * CalculateSumLogAdaptiveness(cds, table)</c>
    /// (Zhang eq. 5).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="lambda"/> is not finite.</exception>
    public static double CalculateObjective(string codingSequence, CodonUsageTable table, double lambda)
    {
        if (!double.IsFinite(lambda)) throw new ArgumentOutOfRangeException(nameof(lambda), lambda, "lambda must be finite.");
        double sum = CalculateSumLogAdaptiveness(codingSequence, table);
        return CalculateMfeNoDangles(codingSequence) - lambda * sum;
    }

    /// <summary>
    /// <c>sum_i ln w(codon_i)</c> over every codon of <paramref name="codingSequence"/> (Met, Trp and stop codons included),
    /// <c>w = f(codon) / max f(synonymous codons)</c> (Zhang eq. 3).
    /// </summary>
    /// <exception cref="ArgumentException">The length is not a multiple of 3 or a triplet is not one of the 64 codons.</exception>
    public static double CalculateSumLogAdaptiveness(string codingSequence, CodonUsageTable table)
    {
        ArgumentNullException.ThrowIfNull(codingSequence);
        double[] lnW = LogAdaptiveness(table);
        return SumLog(NormalizeCds(codingSequence), lnW);
    }

    /// <summary>
    /// Codon adaptation index <c>exp((1/n) sum ln w)</c> over all n codons of the sequence, including Met, Trp and the stop codon
    /// (the convention of the LinearDesign reference program and of Zhang eq. 3; Sharp-Li / CodonW exclude Met, Trp and stops).
    /// </summary>
    /// <exception cref="ArgumentException">Empty sequence, length not a multiple of 3, or an unknown codon.</exception>
    public static double CalculateCai(string codingSequence, CodonUsageTable table)
    {
        ArgumentNullException.ThrowIfNull(codingSequence);
        double[] lnW = LogAdaptiveness(table);
        string cds = NormalizeCds(codingSequence);
        if (cds.Length == 0) throw new ArgumentException("The coding sequence is empty.", nameof(codingSequence));
        return Math.Exp(SumLog(cds, lnW) / (cds.Length / 3));
    }

    /// <summary>
    /// log10 of the number of synonymous codings of a protein under the standard genetic code (the stop codon has 3 codons):
    /// <c>sum log10 degeneracy(residue)</c>; the SARS-CoV-2 spike with its stop codon gives 632.373 (2.36 x 10^632, Zhang main text).
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="protein"/> is null.</exception>
    /// <exception cref="ArgumentException">A residue is not one of the 20 amino acids or <c>*</c>.</exception>
    public static double CountSynonymousCodingsLog10(string protein)
    {
        ArgumentNullException.ThrowIfNull(protein);
        string prot = NormalizeProtein(protein, allowInternalStop: true);
        var degeneracy = StandardCode.GroupBy(kv => kv.Value).ToDictionary(g => g.Key, g => g.Count());
        double total = 0.0;
        foreach (char r in prot) total += Math.Log10(degeneracy[r]);
        return total;
    }

    // ------------------------------------------------------------------ input handling

    private static string NormalizeProtein(string protein, bool allowInternalStop)
    {
        // ASCII-only case folding: invariant upper-casing would map U+017F (long s) to 'S' and U+0131 (dotless i) to 'I' and accept
        // letters that are not one-letter amino-acid codes (the reference tool accepts the ASCII letters only).
        string prot = SequenceCase.ToUpperAscii(protein);
        for (int k = 0; k < prot.Length; k++)
        {
            char r = prot[k];
            if (r == '*')
            {
                if (allowInternalStop || k == prot.Length - 1) continue;
                throw new ArgumentException($"A stop codon '*' is allowed only as the last residue (position {k}).", nameof(protein));
            }
            if (AminoAcids.IndexOf(r) < 0)
                throw new ArgumentException($"'{r}' at position {k} is not one of the 20 amino acids or '*'.", nameof(protein));
        }
        return prot;
    }

    private static byte[] ToLetters(string rna)
    {
        var letters = new byte[rna.Length];
        for (int k = 0; k < rna.Length; k++)
        {
            letters[k] = SequenceCase.ToUpperAscii(rna[k]) switch
            {
                'A' => 0,
                'C' => 1,
                'G' => 2,
                'U' or 'T' => 3,
                _ => throw new ArgumentException($"'{rna[k]}' at position {k} is not A, C, G, U or T.", nameof(rna)),
            };
        }
        return letters;
    }

    private static string NormalizeCds(string cds)
    {
        string s = SequenceCase.ToUpperAscii(cds).Replace('T', 'U');
        if (s.Length % 3 != 0) throw new ArgumentException($"The coding sequence length ({s.Length}) is not a multiple of 3.", nameof(cds));
        return s;
    }

    private static int CodonIndex(string codon)
    {
        int idx = 0;
        foreach (char c in codon)
        {
            int v = "UCAG".IndexOf(c);
            if (v < 0) throw new ArgumentException($"'{codon}' is not a codon of A, C, G, U.", nameof(codon));
            idx = idx * 4 + v;
        }
        return idx;
    }

    // ln w of the 64 codons in AllCodons order (Zhang eq. 3: w = frequency / frequency of the most frequent synonymous codon, per family of
    // the standard code, stop codons as one family). This is not CodonUsageAnalyzer's adaptiveness (CodonW 0.0001 -> 0.01 substitution
    // and no stop family), hence its own few lines.
    internal static double[] LogAdaptiveness(CodonUsageTable table)
    {
        if (table.CodonFrequencies is null) throw new ArgumentNullException(nameof(table), "The codon table has no frequencies.");
        if (table.CodonFrequencies.Count != 64)
            throw new ArgumentException($"The codon table must contain exactly 64 codons (has {table.CodonFrequencies.Count}).", nameof(table));
        var freq = new double[64];
        var seen = new bool[64];
        foreach (var (codon, f) in table.CodonFrequencies)
        {
            string key = SequenceCase.ToUpperAscii(codon).Replace('T', 'U');
            if (key.Length != 3) throw new ArgumentException($"'{codon}' is not a codon.", nameof(table));
            int idx = CodonIndex(key);
            if (seen[idx]) throw new ArgumentException($"Codon {key} occurs twice in the table.", nameof(table));
            if (!(f > 0) || double.IsInfinity(f))
                throw new ArgumentException($"The frequency of {key} must be positive and finite (is {f.ToString(CultureInfo.InvariantCulture)}).", nameof(table));
            seen[idx] = true;
            freq[idx] = f;
        }
        var max = new Dictionary<char, double>();
        for (int c = 0; c < 64; c++)
        {
            char aa = StandardCode[AllCodons[c]];
            max[aa] = max.TryGetValue(aa, out double m) ? Math.Max(m, freq[c]) : freq[c];
        }
        var lnW = new double[64];
        for (int c = 0; c < 64; c++) lnW[c] = Math.Log(freq[c] / max[StandardCode[AllCodons[c]]]);
        return lnW;
    }

    private static double SumLog(string cds, double[] lnW)
    {
        double sum = 0.0;
        for (int k = 0; k < cds.Length; k += 3) sum += lnW[CodonIndex(cds.Substring(k, 3))];
        return sum;
    }

    private static IReadOnlyList<(int B0, int B1, int B2, double Cost)> Family(char residue, double[] lnW, double lambda, bool infinite)
    {
        var list = new List<(int, int, int, double)>();
        double best = double.NegativeInfinity;
        for (int c = 0; c < 64; c++)
            if (StandardCode[AllCodons[c]] == residue && lnW[c] > best) best = lnW[c];
        for (int c = 0; c < 64; c++)
        {
            if (StandardCode[AllCodons[c]] != residue) continue;
            if (infinite && lnW[c] < best) continue;
            string cod = AllCodons[c];
            double cost = lambda == 0.0 ? 0.0 : -lambda * lnW[c];
            list.Add((Letter(cod[0]), Letter(cod[1]), Letter(cod[2]), cost));
        }
        return list;
    }

    private static int Letter(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };

    // ------------------------------------------------------------------ design

    private static (string Sequence, string Structure, double Mfe) DesignCore(
        IReadOnlyList<IReadOnlyList<(int B0, int B1, int B2, double Cost)>> families, int beam, CancellationToken ct)
    {
        MrnaCodingLattice lattice = MrnaCodingLattice.ForCodons(families);
        return FoldLattice(lattice, beam, ct);
    }

    private static (string Sequence, string Structure, double Mfe) FoldLattice(MrnaCodingLattice lattice, int beam, CancellationToken ct)
    {
        var folder = new MrnaLatticeFolder(lattice, beam, ct);
        double total = folder.Fill();
        MrnaLatticeFolder.Trace trace = folder.TraceBack();
        int n = lattice.Length;
        var seq = new StringBuilder(n);
        double weights = 0.0;
        for (int k = 0; k < n; k++)
        {
            int g = lattice.EdgeStart[k] + trace.Edges[k];
            seq.Append("ACGU"[lattice.Label[g]]);
            weights += lattice.Weight[g];
        }
        var dots = new char[n];
        Array.Fill(dots, '.');
        foreach (var (i, j) in trace.Pairs)
        {
            dots[i] = '(';
            dots[j] = ')';
        }
        return (seq.ToString(), new string(dots), Math.Round(total - weights, 2) + 0.0);
    }

    private static void CheckLeaderWork(string protein, List<IReadOnlyList<(int B0, int B1, int B2, double Cost)>> families)
    {
        int lead = Math.Min(LeaderCodons, protein.Length);
        double count = 1.0;
        for (int m = 0; m < lead; m++) count *= families[m].Count;
        double n = 3.0 * protein.Length;
        if (count * n * n * n > MaxLeaderRefoldWork)
            throw new ArgumentException(
                $"The leader step would refold {count:F0} candidate codings of a {n:F0} nt sequence (work {count * n * n * n:E1} > {MaxLeaderRefoldWork:E0}); " +
                "use a shorter protein, a leader of fewer degenerate codons or leaderUnpaired = false (docs/Validation/LIMITATIONS.md, MRNA-CODON-STRUCT-001).",
                nameof(protein));
    }

    // Zhang Methods, "Additional design constraints" (a): design the CDS except its 5' leader, enumerate every coding of the leader
    // codons, refold each concatenation, keep the one with the most unpaired nucleotides in the leader (A6: ties by objective, then ordinal).
    private static (string Sequence, string Structure, double Mfe) ApplyLeader(
        string prot, List<IReadOnlyList<(int B0, int B1, int B2, double Cost)>> families, double[] lnW, double lambda, bool infinite,
        int beam, CancellationToken ct)
    {
        int lead = Math.Min(LeaderCodons, prot.Length);
        string rest = lead < prot.Length
            ? DesignCore(families.Skip(lead).ToList(), beam, ct).Sequence
            : string.Empty;

        var candidates = new List<string> { string.Empty };
        for (int m = 0; m < lead; m++)
        {
            var next = new List<string>();
            foreach (string prefix in candidates)
                foreach (var codon in families[m])
                    next.Add(prefix + "ACGU"[codon.B0] + "ACGU"[codon.B1] + "ACGU"[codon.B2]);
            candidates = next;
        }

        string bestSeq = string.Empty, bestStructure = string.Empty;
        double bestMfe = 0.0, bestObjective = double.PositiveInfinity;
        int bestUnpaired = -1;
        foreach (string cand in candidates)
        {
            ct.ThrowIfCancellationRequested();
            string seq = cand + rest;
            (string _, string structure, double mfe) = FoldLattice(MrnaCodingLattice.ForSequence(ToLetters(seq)), 0, ct);
            int unpaired = structure.Take(Math.Min(3 * LeaderCodons, structure.Length)).Count(c => c == '.');
            double objective = infinite ? mfe : mfe - lambda * SumLog(seq, lnW);
            bool better = unpaired > bestUnpaired
                || unpaired == bestUnpaired && (objective < bestObjective - 1e-9
                    || Math.Abs(objective - bestObjective) <= 1e-9 && string.CompareOrdinal(seq, bestSeq) < 0);
            if (!better) continue;
            bestUnpaired = unpaired;
            bestObjective = objective;
            bestSeq = seq;
            bestStructure = structure;
            bestMfe = mfe;
        }
        return (bestSeq, bestStructure, bestMfe);
    }
}
