namespace Seqeron.Genomics.Oncology;

/// <summary>Proteasome type of the ProteaSMM cleavage matrices (Tenzer 2005; IEDB processing tool).</summary>
public enum ProteasomeType
{
    /// <summary>Constitutive proteasome matrix.</summary>
    Constitutive,

    /// <summary>Immunoproteasome matrix.</summary>
    Immuno,
}

/// <summary>Handling of the N-terminal precursor for a peptide at the first position of the protein.</summary>
public enum TapPrecursorPolicy
{
    /// <summary>NetCTLpan 1.1 rule: the peptide alone is scored when there is no N-terminal precursor.</summary>
    PeptideOnly,

    /// <summary>NetCTL 1.1 rule: the missing precursor residue contributes 0 to matrix column 1.</summary>
    ZeroPad,
}

/// <summary>Weights of the NetCTL-style combined score (MHC binding, C-terminal cleavage, TAP transport).</summary>
/// <param name="Mhc">Weight of the MHC-binding term.</param>
/// <param name="Cleavage">Weight of the C-terminal cleavage term.</param>
/// <param name="Tap">Weight of the TAP transport-efficiency term.</param>
public readonly record struct ProcessingWeights(double Mhc, double Cleavage, double Tap)
{
    /// <summary>NetCTL 1.x defaults (Larsen 2005; DTU service page): 1 / 0.1 / 0.05.</summary>
    public static ProcessingWeights NetCtl => new(1.0, 0.1, 0.05);

    /// <summary>NetCTLpan 1.1 defaults (Stranzl 2010; IEDB_NetChop-3.0 README): 1 / 0.225 / 0.025.</summary>
    public static ProcessingWeights NetCtlPan => new(1.0, 0.225, 0.025);
}

/// <summary>One scored peptide of <see cref="AntigenProcessing.ScoreProtein"/>.</summary>
/// <param name="Start">0-based start of the peptide in the protein.</param>
/// <param name="Peptide">The peptide (upper-case).</param>
/// <param name="Mhc">The caller-supplied MHC-binding score.</param>
/// <param name="Cleavage">The caller-supplied cleavage score at the peptide's C-terminal residue.</param>
/// <param name="Tap">The TAP transport efficiency (NetCTL sign, high = efficient).</param>
/// <param name="Combined">The weighted sum.</param>
public readonly record struct ProcessedPeptide(int Start, string Peptide, double Mhc, double Cleavage, double Tap, double Combined);

/// <summary>
/// Class-I antigen-processing models (NEO-PROCESS-001, gap-analysis item 48): TAP transport efficiency (Peters 2003 matrix
/// with the NetCTL / NetCTLpan rule), ProteaSMM proteasomal cleavage (constitutive and immuno matrices of the IEDB
/// processing tool), the NetCTL / NetCTLpan weighted combined score and the IEDB processing / total score.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// <para>TAP (Larsen 2005, Eur J Immunol 35:2295, doi:10.1002/eji.200425811; Stranzl 2010, Immunogenetics 62:357,
/// doi:10.1007/s00251-010-0441-4; Peters 2003, J Immunol 171:1741): the 9 x 20 matrix is applied to the three N-terminal
/// residues (down-weighted by 0.2) and the C-terminal residue of a peptide of any length; the sign is flipped so that high
/// means efficient transport; the value of a peptide is the mean of the peptide and of its precursor extended by the
/// preceding protein residue. Reference tools: NetCTL 1.1 / NetCTLpan 1.1 from IEDB_NetChop-3.0.</para>
/// <para>ProteaSMM (Tenzer 2005, Cell Mol Life Sci 62:1025; Calis 2014): score of the 10-residue window P6..P4' around the
/// peptide's C-terminal residue = constant + sum of the position entries; reference: IEDB processing API.</para>
/// <para>NetChop (Kesmir 2002; Nielsen 2005) network weights are licensed and not redistributable: per-residue cleavage
/// scores for <see cref="ScoreProtein"/> are supplied by the caller. The ProteaSMM score is NOT interchangeable with the
/// NetChop 0..1 scale on which the published weights were fitted (Larsen 2005). Matrix values: epytope 4.0.1 (BSD-3-Clause).</para>
/// </remarks>
public static partial class AntigenProcessing
{
    /// <summary>Weight of the N-terminal part of the TAP score relative to the C-terminus (Larsen 2005; Stranzl 2010).</summary>
    public const double TapNTerminalWeight = 0.2;

    /// <summary>Shortest peptide scored by the TAP model (NetCTLpan minimum; ASSUMPTION 1 of NEO-PROCESS-001).</summary>
    public const int TapMinPeptideLength = 8;

    /// <summary>Longest peptide scored by the TAP model (class I window; ASSUMPTION 2 of NEO-PROCESS-001).</summary>
    public const int TapMaxPeptideLength = 14;

    /// <summary>Length of the ProteaSMM window P6..P4' (epytope <c>proteasmm_*_10</c>).</summary>
    public const int ProteasomeWindowLength = 10;

    /// <summary>Window residues upstream of (and including the P1 of) the cleavage site: P6..P1 = 6 (epytope cleavage position 6).</summary>
    public const int ProteasomeResiduesUpstream = 6;

    private const string Alphabet = "ACDEFGHIKLMNPQRSTVWY";
    private const int TapColumns = 9;

    #region Matrix access

    /// <summary>
    /// Value of the Peters (2003) TAP matrix in ln IC50 units as printed in the NetCTL <c>tap.logodds.mat</c> (lower = better
    /// transport; NetCTL multiplies by -1). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="position">Matrix column 0..8.</param>
    /// <param name="residue">One of the 20 standard residues (either case).</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="position"/> outside 0..8.</exception>
    /// <exception cref="ArgumentException"><paramref name="residue"/> is not a standard residue.</exception>
    public static double TapMatrixValue(int position, char residue)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(position);
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(position, TapColumns);
        return TapMatrix[position][ResidueColumn(residue, nameof(residue))];
    }

    /// <summary>
    /// Entry of the ProteaSMM matrix of the given proteasome type (window position 0..9 = P6..P4'). Research-grade, alpha,
    /// not for clinical or diagnostic use.
    /// </summary>
    /// <param name="type">Constitutive or immuno matrix.</param>
    /// <param name="position">Window position 0..9.</param>
    /// <param name="residue">One of the 20 standard residues (either case).</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="position"/> outside 0..9 or <paramref name="type"/> undefined.</exception>
    /// <exception cref="ArgumentException"><paramref name="residue"/> is not a standard residue.</exception>
    public static double ProteasomeMatrixValue(ProteasomeType type, int position, char residue)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(position);
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(position, ProteasomeWindowLength);
        return ProteasomeMatrix(type)[position][ResidueColumn(residue, nameof(residue))];
    }

    /// <summary>Additive constant of the ProteaSMM score (constitutive 1.03283, immuno 1.23437; epytope <c>con</c>).</summary>
    /// <param name="type">Constitutive or immuno matrix.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="type"/> is undefined.</exception>
    public static double ProteasomeConstant(ProteasomeType type) => type switch
    {
        ProteasomeType.Constitutive => ProteasomeConstantConstitutive,
        ProteasomeType.Immuno => ProteasomeConstantImmuno,
        _ => throw new ArgumentOutOfRangeException(nameof(type), type, "Unknown proteasome type."),
    };

    private static double[][] ProteasomeMatrix(ProteasomeType type) => type switch
    {
        ProteasomeType.Constitutive => ProteasomeMatrixConstitutive,
        ProteasomeType.Immuno => ProteasomeMatrixImmuno,
        _ => throw new ArgumentOutOfRangeException(nameof(type), type, "Unknown proteasome type."),
    };

    private static int ResidueColumn(char residue, string paramName)
    {
        int column = Alphabet.IndexOf(char.ToUpperInvariant(residue));
        if (column < 0)
        {
            throw new ArgumentException($"Residue '{residue}' is not one of the 20 standard amino acids ACDEFGHIKLMNPQRSTVWY.", paramName);
        }
        return column;
    }

    private static string NormalizeSequence(string? sequence, string paramName)
    {
        ArgumentNullException.ThrowIfNull(sequence, paramName);
        if (sequence.Length == 0)
        {
            throw new ArgumentException("The sequence is empty.", paramName);
        }
        string upper = sequence.ToUpperInvariant();
        foreach (char c in upper)
        {
            _ = ResidueColumn(c, paramName);
        }
        return upper;
    }

    #endregion

    #region TAP

    /// <summary>
    /// TAP transport score of one peptide WITHOUT precursor: <c>-(w*(m1[a1]+m2[a2]+m3[a3]) + m9[a_last])</c> (Larsen 2005,
    /// Stranzl 2010; the matrix of Peters 2003 multiplied by -1 so that high = efficient). Equals the negated raw output of the
    /// NetCTL 1.1 <c>tappred_mat</c> for 9-mers. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="peptide">Peptide of 8..14 standard residues (either case).</param>
    /// <param name="nTerminalWeight">Weight of the N-terminal part (default 0.2).</param>
    /// <exception cref="ArgumentNullException"><paramref name="peptide"/> is null.</exception>
    /// <exception cref="ArgumentException">Empty peptide or non-standard residue.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Length outside 8..14, or a negative / non-finite weight.</exception>
    public static double TapScore(string peptide, double nTerminalWeight = TapNTerminalWeight)
    {
        string p = NormalizeSequence(peptide, nameof(peptide));
        RequireTapLength(p.Length, nameof(peptide));
        RequireFiniteNonNegative(nTerminalWeight, nameof(nTerminalWeight));
        return RawTapScore(p, 0, p.Length, nTerminalWeight);
    }

    /// <summary>
    /// TAP transport efficiency of a peptide: the mean of the peptide score and of the score of its precursor extended by
    /// one N-terminal residue (Larsen 2005; Stranzl 2010). Without a precursor (peptide at the protein start) the policy
    /// decides: <see cref="TapPrecursorPolicy.PeptideOnly"/> (NetCTLpan 1.1) scores the peptide alone,
    /// <see cref="TapPrecursorPolicy.ZeroPad"/> (NetCTL 1.1) gives the missing residue the value 0. Research-grade, alpha,
    /// not for clinical or diagnostic use.
    /// </summary>
    /// <param name="peptide">Peptide of 8..14 standard residues (either case).</param>
    /// <param name="precursorResidue">The residue preceding the peptide in the protein, or null at the protein start.</param>
    /// <param name="policy">Behaviour for <paramref name="precursorResidue"/> = null.</param>
    /// <exception cref="ArgumentNullException"><paramref name="peptide"/> is null.</exception>
    /// <exception cref="ArgumentException">Empty peptide or non-standard residue (also of the precursor).</exception>
    /// <exception cref="ArgumentOutOfRangeException">Length outside 8..14 or an undefined policy.</exception>
    public static double TapTransportEfficiency(string peptide, char? precursorResidue, TapPrecursorPolicy policy = TapPrecursorPolicy.PeptideOnly)
    {
        string p = NormalizeSequence(peptide, nameof(peptide));
        RequireTapLength(p.Length, nameof(peptide));
        RequirePolicy(policy);
        int? precursor = precursorResidue is { } r ? ResidueColumn(r, nameof(precursorResidue)) : null;
        return TransportEfficiency(p, 0, p.Length, precursor, policy);
    }

    /// <summary>
    /// TAP transport efficiency of every peptide of <paramref name="peptideLength"/> in a protein (one value per start
    /// 0..n-L; the precursor is the residue before the start). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="protein">Protein of standard residues (either case).</param>
    /// <param name="peptideLength">Peptide length 8..14.</param>
    /// <param name="policy">Behaviour for the peptide at the protein start.</param>
    /// <returns>An empty array when the protein is shorter than the peptide.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="protein"/> is null.</exception>
    /// <exception cref="ArgumentException">Empty protein or non-standard residue.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Length outside 8..14 or an undefined policy.</exception>
    public static double[] TapTransportEfficiencies(string protein, int peptideLength, TapPrecursorPolicy policy = TapPrecursorPolicy.PeptideOnly)
    {
        string s = NormalizeSequence(protein, nameof(protein));
        RequireTapLength(peptideLength, nameof(peptideLength));
        RequirePolicy(policy);
        int count = Math.Max(0, s.Length - peptideLength + 1);
        var result = new double[count];
        for (int start = 0; start < count; start++)
        {
            int? precursor = start > 0 ? Alphabet.IndexOf(s[start - 1]) : null;
            result[start] = TransportEfficiency(s, start, peptideLength, precursor, policy);
        }
        return result;
    }

    /// <summary>
    /// Converts a ln-unit TAP value to log10 units (division by ln 10), the unit of the IEDB processing tool.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="lnScore">The score in natural-log units.</param>
    public static double ToLog10Units(double lnScore) => lnScore / Math.Log(10.0);

    private static void RequireTapLength(int length, string paramName)
    {
        if (length < TapMinPeptideLength || length > TapMaxPeptideLength)
        {
            throw new ArgumentOutOfRangeException(paramName, length, $"Length must be {TapMinPeptideLength}..{TapMaxPeptideLength}.");
        }
    }

    private static void RequirePolicy(TapPrecursorPolicy policy)
    {
        if (policy is not (TapPrecursorPolicy.PeptideOnly or TapPrecursorPolicy.ZeroPad))
        {
            throw new ArgumentOutOfRangeException(nameof(policy), policy, "Unknown precursor policy.");
        }
    }

    private static void RequireFiniteNonNegative(double value, string paramName)
    {
        if (!double.IsFinite(value) || value < 0)
        {
            throw new ArgumentOutOfRangeException(paramName, value, "Must be finite and non-negative.");
        }
    }

    // Score of s[start .. start+length) on the 9-column matrix: columns 0..2 from the first three residues, column 8 from the last.
    private static double RawTapScore(string s, int start, int length, double nTerminalWeight)
    {
        double n = TapMatrix[0][Alphabet.IndexOf(s[start])]
                 + TapMatrix[1][Alphabet.IndexOf(s[start + 1])]
                 + TapMatrix[2][Alphabet.IndexOf(s[start + 2])];
        return -(nTerminalWeight * n + TapMatrix[8][Alphabet.IndexOf(s[start + length - 1])]);
    }

    private static double TransportEfficiency(string s, int start, int length, int? precursorColumn, TapPrecursorPolicy policy)
    {
        double peptide = RawTapScore(s, start, length, TapNTerminalWeight);
        if (precursorColumn is null && policy == TapPrecursorPolicy.PeptideOnly)
        {
            return peptide;
        }
        // Precursor = residue + peptide: the residue takes matrix column 0 (0 when missing), the peptide's first two residues columns 1 and 2.
        double first = precursorColumn is { } c ? TapMatrix[0][c] : 0.0;
        double precursor = -(TapNTerminalWeight * (first
                              + TapMatrix[1][Alphabet.IndexOf(s[start])]
                              + TapMatrix[2][Alphabet.IndexOf(s[start + 1])])
                            + TapMatrix[8][Alphabet.IndexOf(s[start + length - 1])]);
        return (peptide + precursor) / 2.0;
    }

    #endregion

    #region Proteasome

    /// <summary>
    /// ProteaSMM score of the cleavage after residue <paramref name="cTerminalIndex"/> (the peptide's C-terminal residue):
    /// constant + sum over the 10-residue window P6..P4' (<c>protein[idx-5 .. idx+4]</c>) of the matrix entries (Tenzer 2005;
    /// epytope <c>ProteaSMMConsecutive</c> / <c>ProteaSMMImmuno</c>; IEDB processing tool). Research-grade, alpha, not for
    /// clinical or diagnostic use.
    /// </summary>
    /// <param name="protein">Protein of standard residues (either case).</param>
    /// <param name="cTerminalIndex">0-based index of the C-terminal residue of the peptide.</param>
    /// <param name="type">Constitutive or immuno matrix.</param>
    /// <exception cref="ArgumentNullException"><paramref name="protein"/> is null.</exception>
    /// <exception cref="ArgumentException">Empty protein or non-standard residue.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The window leaves the protein (ASSUMPTION 3: no padding is invented), or an undefined type.</exception>
    public static double ProteasomeCleavageScore(string protein, int cTerminalIndex, ProteasomeType type)
    {
        string s = NormalizeSequence(protein, nameof(protein));
        double[][] matrix = ProteasomeMatrix(type);
        if (!WindowFits(s.Length, cTerminalIndex))
        {
            throw new ArgumentOutOfRangeException(nameof(cTerminalIndex), cTerminalIndex,
                $"The window P6..P4' (indices {cTerminalIndex - ProteasomeResiduesUpstream + 1}..{cTerminalIndex + ProteasomeWindowLength - ProteasomeResiduesUpstream}) leaves the protein of length {s.Length}.");
        }
        return WindowScore(s, cTerminalIndex, matrix, ProteasomeConstant(type));
    }

    /// <summary>
    /// Non-throwing form of <see cref="ProteasomeCleavageScore"/>: false (and NaN) when the window leaves the protein.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="protein">Protein of standard residues (either case).</param>
    /// <param name="cTerminalIndex">0-based index of the C-terminal residue of the peptide.</param>
    /// <param name="type">Constitutive or immuno matrix.</param>
    /// <param name="score">The score, or NaN.</param>
    /// <returns>True when a full window exists.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="protein"/> is null.</exception>
    /// <exception cref="ArgumentException">Empty protein or non-standard residue.</exception>
    public static bool TryProteasomeCleavageScore(string protein, int cTerminalIndex, ProteasomeType type, out double score)
    {
        string s = NormalizeSequence(protein, nameof(protein));
        double[][] matrix = ProteasomeMatrix(type);
        if (!WindowFits(s.Length, cTerminalIndex))
        {
            score = double.NaN;
            return false;
        }
        score = WindowScore(s, cTerminalIndex, matrix, ProteasomeConstant(type));
        return true;
    }

    /// <summary>
    /// ProteaSMM score at every residue of a protein; NaN where the window P6..P4' leaves the protein (the first five and
    /// last four residues). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="protein">Protein of standard residues (either case).</param>
    /// <param name="type">Constitutive or immuno matrix.</param>
    /// <exception cref="ArgumentNullException"><paramref name="protein"/> is null.</exception>
    /// <exception cref="ArgumentException">Empty protein or non-standard residue.</exception>
    public static double[] ProteasomeCleavageScores(string protein, ProteasomeType type)
    {
        string s = NormalizeSequence(protein, nameof(protein));
        double[][] matrix = ProteasomeMatrix(type);
        double constant = ProteasomeConstant(type);
        var scores = new double[s.Length];
        for (int i = 0; i < s.Length; i++)
        {
            scores[i] = WindowFits(s.Length, i) ? WindowScore(s, i, matrix, constant) : double.NaN;
        }
        return scores;
    }

    private static bool WindowFits(int length, int index) =>
        index >= ProteasomeResiduesUpstream - 1 && index + (ProteasomeWindowLength - ProteasomeResiduesUpstream) < length;

    private static double WindowScore(string s, int cTerminalIndex, double[][] matrix, double constant)
    {
        int first = cTerminalIndex - ProteasomeResiduesUpstream + 1;
        double sum = constant;
        for (int j = 0; j < ProteasomeWindowLength; j++)
        {
            sum += matrix[j][Alphabet.IndexOf(s[first + j])];
        }
        return sum;
    }

    #endregion

    #region Combined scores

    /// <summary>
    /// NetCTL / NetCTLpan combined score: <c>wMhc*mhc + wCleavage*cleavage + wTap*tap</c> (Larsen 2005; Stranzl 2010). The
    /// published weights are bound to NetChop 0..1 cleavage scores and the MHC scale of the original tool (ASSUMPTION 5:
    /// documented, not enforced). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="mhc">MHC-binding score.</param>
    /// <param name="cleavage">C-terminal cleavage score.</param>
    /// <param name="tap">TAP transport efficiency (NetCTL sign).</param>
    /// <param name="weights">The weights (finite, non-negative).</param>
    /// <exception cref="ArgumentOutOfRangeException">A score is not finite or a weight is negative / not finite.</exception>
    public static double CombinedScore(double mhc, double cleavage, double tap, ProcessingWeights weights)
    {
        RequireFinite(mhc, nameof(mhc));
        RequireFinite(cleavage, nameof(cleavage));
        RequireFinite(tap, nameof(tap));
        RequireFiniteNonNegative(weights.Mhc, nameof(weights));
        RequireFiniteNonNegative(weights.Cleavage, nameof(weights));
        RequireFiniteNonNegative(weights.Tap, nameof(weights));
        return weights.Mhc * mhc + weights.Cleavage * cleavage + weights.Tap * tap;
    }

    /// <summary>
    /// NetCTL-style scoring of every peptide of a protein: TAP from the matrix model, the supplied MHC score of each peptide
    /// and the supplied per-residue cleavage score at the peptide's C-terminal residue (for example the NetChop C-term 3.0
    /// output), combined with <paramref name="weights"/>. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="protein">Protein of standard residues (either case).</param>
    /// <param name="peptideLength">Peptide length 8..14.</param>
    /// <param name="mhcScores">One score per start 0..n-L.</param>
    /// <param name="cleavagePerResidue">One score per residue.</param>
    /// <param name="weights">The weights (see <see cref="ProcessingWeights.NetCtl"/>, <see cref="ProcessingWeights.NetCtlPan"/>).</param>
    /// <param name="policy">Behaviour for the peptide at the protein start.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Protein problems or a wrong number of scores.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A score is not finite, a weight is invalid or the length is out of range.</exception>
    public static IReadOnlyList<ProcessedPeptide> ScoreProtein(
        string protein,
        int peptideLength,
        IReadOnlyList<double> mhcScores,
        IReadOnlyList<double> cleavagePerResidue,
        ProcessingWeights weights,
        TapPrecursorPolicy policy = TapPrecursorPolicy.PeptideOnly)
    {
        string s = NormalizeSequence(protein, nameof(protein));
        ArgumentNullException.ThrowIfNull(mhcScores);
        ArgumentNullException.ThrowIfNull(cleavagePerResidue);
        double[] tap = TapTransportEfficiencies(s, peptideLength, policy);
        if (mhcScores.Count != tap.Length)
        {
            throw new ArgumentException($"Expected {tap.Length} MHC scores (one per peptide start), got {mhcScores.Count}.", nameof(mhcScores));
        }
        if (cleavagePerResidue.Count != s.Length)
        {
            throw new ArgumentException($"Expected {s.Length} cleavage scores (one per residue), got {cleavagePerResidue.Count}.", nameof(cleavagePerResidue));
        }
        var result = new ProcessedPeptide[tap.Length];
        for (int start = 0; start < tap.Length; start++)
        {
            double cleavage = cleavagePerResidue[start + peptideLength - 1];
            double mhc = mhcScores[start];
            result[start] = new ProcessedPeptide(start, s.Substring(start, peptideLength), mhc, cleavage, tap[start],
                CombinedScore(mhc, cleavage, tap[start], weights));
        }
        return result;
    }

    /// <summary>
    /// IEDB processing score: proteasome score + TAP score (log10 units); derived from the service outputs (NEO-PROCESS-001
    /// Evidence S5). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="proteasomeScore">ProteaSMM score.</param>
    /// <param name="tapScoreLog10">TAP score in log10 units (<see cref="ToLog10Units"/>).</param>
    /// <exception cref="ArgumentOutOfRangeException">A value is not finite.</exception>
    public static double IedbProcessingScore(double proteasomeScore, double tapScoreLog10)
    {
        RequireFinite(proteasomeScore, nameof(proteasomeScore));
        RequireFinite(tapScoreLog10, nameof(tapScoreLog10));
        return proteasomeScore + tapScoreLog10;
    }

    /// <summary>
    /// IEDB total score: processing score + (-log10 IC50 [nM]) (Evidence S5). Research-grade, alpha, not for clinical or
    /// diagnostic use.
    /// </summary>
    /// <param name="proteasomeScore">ProteaSMM score.</param>
    /// <param name="tapScoreLog10">TAP score in log10 units.</param>
    /// <param name="ic50Nm">Predicted IC50 in nM (positive).</param>
    /// <exception cref="ArgumentOutOfRangeException">A value is not finite or the IC50 is not positive.</exception>
    public static double IedbTotalScore(double proteasomeScore, double tapScoreLog10, double ic50Nm)
    {
        if (!double.IsFinite(ic50Nm) || ic50Nm <= 0)
        {
            throw new ArgumentOutOfRangeException(nameof(ic50Nm), ic50Nm, "The IC50 must be finite and positive.");
        }
        return IedbProcessingScore(proteasomeScore, tapScoreLog10) - Math.Log10(ic50Nm);
    }

    private static void RequireFinite(double value, string paramName)
    {
        if (!double.IsFinite(value))
        {
            throw new ArgumentOutOfRangeException(paramName, value, "Must be finite.");
        }
    }

    #endregion
}
