// MCP-ONCO-001 - neoantigen candidate peptides, MHC binding classification and the matrix / MHCflurry
// affinity predictors.
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// Backing units: ONCO-NEO-001, ONCO-MHC-001
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Oncology;
using Seqeron.Mcp.Workspace;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Neoantigen candidate peptides, the IEDB / NetMHCpan binding classification, the matrix-based (BIMAS and
/// SMM) predictors and the MHCflurry pan-allele affinity predictor. Bindings over
/// <c>OncologyAnalyzer.Neoantigen.cs</c> and <c>MhcflurryAffinityPredictor.cs</c> (units ONCO-NEO-001,
/// ONCO-MHC-001). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region Neoantigen peptides (ONCO-NEO-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.GenerateNeoantigenPeptides(string, char, int, int, int)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs</c>): every window
    /// of the requested lengths that spans a missense substitution (Li et al. 2020, Briefings in
    /// Bioinformatics 21(3):1016-1029; Wells et al. 2020, Cell 183(3):818-834).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="wildTypeProtein">The wild-type protein sequence.</param>
    /// <param name="mutantResidue">The substituted residue.</param>
    /// <param name="mutationPosition">1-based position of the substitution in the protein.</param>
    /// <param name="minLength">Shortest peptide length to generate.</param>
    /// <param name="maxLength">Longest peptide length to generate.</param>
    /// <returns>The mutant peptides with their wild-type counterparts.</returns>
    [McpServerTool(Name = "generate_neoantigen_peptides", Title = "Oncology — Generate Neoantigen Peptides", ReadOnly = true, OpenWorld = false)]
    [Description("Enumerate the neoantigen candidate peptides of a missense substitution: every window of each requested length that SPANS the mutated residue, each paired with the wild-type peptide of the same window, which differs from it in that one residue only. The default lengths are the NetMHCpan-4.1 class I window 8-14, and a mutation near a terminus simply yields fewer windows (Li et al. 2020, Briefings in Bioinformatics 21(3):1016-1029; Wells et al. 2020, Cell 183(3):818-834)." + ResearchGrade)]
    public static GenerateNeoantigenPeptidesResult GenerateNeoantigenPeptides(
        [Description("The wild-type protein sequence, one letter per residue; must be non-empty.")] string wildTypeProtein,
        [Description("The substituted residue: a single standard amino-acid letter.")] string mutantResidue,
        [Description("1-based position of the substitution in the protein.")] int mutationPosition,
        [Description("Shortest peptide length to generate (>= 1; default 8, the NetMHCpan-4.1 class I minimum).")] int minLength = OncologyAnalyzer.MhcClassIMinPeptideLength,
        [Description("Longest peptide length to generate (>= minLength; default 14, the NetMHCpan-4.1 class I maximum).")] int maxLength = OncologyAnalyzer.MhcClassIMaxPeptideLength)
    {
        RequireNotNull(wildTypeProtein, nameof(wildTypeProtein));
        char residue = ParseAminoAcid(mutantResidue, nameof(mutantResidue));
        if (mutationPosition < 1 || mutationPosition > wildTypeProtein.Length)
        {
            throw new ArgumentException(
                $"The mutation position must be in [1, {wildTypeProtein.Length}] (got {mutationPosition}).",
                nameof(mutationPosition));
        }

        var peptides = OncologyAnalyzer.GenerateNeoantigenPeptides(
            wildTypeProtein, residue, mutationPosition, minLength, maxLength);

        return new GenerateNeoantigenPeptidesResult(
            [.. peptides.Select(p => new NeoantigenPeptideItem(
                p.Length, p.StartPosition, p.MutantPeptide, p.WildTypePeptide, p.MutationOffset))]);
    }

    #endregion

    #region MHC binding classification (ONCO-MHC-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.IsValidPeptideLength(int, MhcClass)</c>: the class I window 8-14
    /// (Reynisson et al. 2020, Nucleic Acids Research 48(W1):W449-W454) and the class II window 13-25 (IEDB
    /// MHC class II tool description).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="length">The peptide length to test.</param>
    /// <param name="mhcClass">The MHC class.</param>
    /// <returns>Whether that length lies in the class's binding window.</returns>
    [McpServerTool(Name = "is_valid_peptide_length", Title = "Oncology — Is Valid Peptide Length", ReadOnly = true, OpenWorld = false)]
    [Description("Whether a peptide length can bind the given MHC class at all: 8-14 residues for class I, whose closed groove limits the ligand (NetMHCpan-4.1, Reynisson et al. 2020, Nucleic Acids Research 48(W1):W449-W454), and 13-25 for class II, whose open groove lets the peptide extend (IEDB MHC class II tool description). A non-positive length is never valid." + ResearchGrade)]
    public static IsValidPeptideLengthResult IsValidPeptideLength(
        [Description("The peptide length in residues.")] int length,
        [Description("MHC class name, case-insensitive: ClassI or ClassII.")] string mhcClass)
    {
        RequireNotNull(mhcClass, nameof(mhcClass));

        return new IsValidPeptideLengthResult(OncologyAnalyzer.IsValidPeptideLength(
            length, ParseEnum<OncologyAnalyzer.MhcClass>(mhcClass, nameof(mhcClass))));
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyBindingAffinity(double)</c>: the IEDB affinity tiers,
    /// strong &lt; 50 nM and weak &lt; 500 nM, both strict (Sette et al. 1994, Journal of Immunology
    /// 153(12):5586-5592; IEDB).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="ic50Nm">The predicted IC50 in nM.</param>
    /// <returns>The binding-strength tier of that affinity.</returns>
    [McpServerTool(Name = "classify_binding_affinity", Title = "Oncology — Classify Binding Affinity", ReadOnly = true, OpenWorld = false)]
    [Description("Classify a predicted peptide-MHC IC50 into the IEDB affinity tiers: below 50 nM a strong binder, below 500 nM a weak binder, otherwise a non-binder. Both cut-offs are strict, so exactly 50 nM is weak and exactly 500 nM is a non-binder (IEDB high / intermediate affinity; Sette et al. 1994, Journal of Immunology 153(12):5586-5592)." + ResearchGrade)]
    public static ClassifyBindingAffinityResult ClassifyBindingAffinity(
        [Description("Predicted IC50 in nM: a finite concentration greater than 0.")] double ic50Nm)
    {
        RequirePositive(ic50Nm, nameof(ic50Nm));

        return new ClassifyBindingAffinityResult(
            OncologyAnalyzer.ClassifyBindingAffinity(ic50Nm).ToString());
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyBindingRank(double, MhcClass)</c>: the NetMHCpan-4.1 %Rank
    /// cut-offs, class I SB &lt; 0.5 / WB &lt; 2 and class II SB &lt; 2 / WB &lt; 10, all strict
    /// (Reynisson et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="percentRank">The percentile rank of the peptide against random peptides.</param>
    /// <param name="mhcClass">The MHC class.</param>
    /// <returns>The binding-strength tier of that rank.</returns>
    [McpServerTool(Name = "classify_binding_rank", Title = "Oncology — Classify Binding Rank", ReadOnly = true, OpenWorld = false)]
    [Description("Classify a NetMHCpan %Rank - the peptide's percentile against random peptides for the same allele, which NetMHCpan recommends over the raw affinity: for class I a rank below 0.5 is a strong and below 2 a weak binder, for class II below 2 and below 10; all cut-offs are strict (Reynisson et al. 2020, Nucleic Acids Research 48(W1):W449-W454)." + ResearchGrade)]
    public static ClassifyBindingRankResult ClassifyBindingRank(
        [Description("Percentile rank in [0, 100], finite.")] double percentRank,
        [Description("MHC class name, case-insensitive: ClassI or ClassII.")] string mhcClass)
    {
        var parsed = ParseEnum<OncologyAnalyzer.MhcClass>(mhcClass, nameof(mhcClass));
        RequireFinite(percentRank, nameof(percentRank));
        if (percentRank is < 0.0 or > 100.0)
        {
            throw new ArgumentException(
                $"A percentile rank in [0, 100] is required (got {percentRank}).", nameof(percentRank));
        }

        return new ClassifyBindingRankResult(
            OncologyAnalyzer.ClassifyBindingRank(percentRank, parsed).ToString());
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyMhcBinding(int, double, MhcClass)</c>: the length gate
    /// followed by the IEDB affinity tiers (Reynisson et al. 2020; Sette et al. 1994).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="peptideLength">The peptide length in residues.</param>
    /// <param name="ic50Nm">The predicted IC50 in nM.</param>
    /// <param name="mhcClass">The MHC class.</param>
    /// <returns>The binding-strength tier, or NonBinder when the length cannot bind.</returns>
    [McpServerTool(Name = "classify_mhc_binding", Title = "Oncology — Classify MHC Binding", ReadOnly = true, OpenWorld = false)]
    [Description("Classify a peptide-MHC pair by LENGTH FIRST and affinity second: a peptide outside the class's binding window (class I 8-14, class II 13-25) is a non-binder however strong its predicted affinity, and only a peptide of a valid length is graded by the IEDB tiers strong < 50 nM / weak < 500 nM (Reynisson et al. 2020; Sette et al. 1994, Journal of Immunology 153(12):5586-5592)." + ResearchGrade)]
    public static ClassifyMhcBindingResult ClassifyMhcBinding(
        [Description("The peptide length in residues.")] int peptideLength,
        [Description("Predicted IC50 in nM: a finite concentration greater than 0; only read when the length can bind.")] double ic50Nm,
        [Description("MHC class name, case-insensitive: ClassI or ClassII.")] string mhcClass)
    {
        var parsed = ParseEnum<OncologyAnalyzer.MhcClass>(mhcClass, nameof(mhcClass));

        // The library grades the affinity only once the length gate is passed, so the IC50 of a peptide that
        // cannot bind at all is never read - and is therefore not validated either.
        if (OncologyAnalyzer.IsValidPeptideLength(peptideLength, parsed))
        {
            RequirePositive(ic50Nm, nameof(ic50Nm));
        }

        return new ClassifyMhcBindingResult(
            OncologyAnalyzer.ClassifyMhcBinding(peptideLength, ic50Nm, parsed).ToString());
    }

    #endregion

    #region Matrix-based prediction (ONCO-MHC-001, guarded)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.LoadScoringMatrix(IEnumerable&lt;string&gt;)</c> and
    /// <c>OncologyAnalyzer.PredictBindingHalfLifeBimas(string, PmhcScoringMatrix)</c>: the BIMAS product rule
    /// T-half = finalConstant x product of the per-position coefficients, an unlisted residue contributing
    /// 1.00 (BIMAS, "Information &amp; background on the HLA peptide motif searches", NIH/CIT/CBEL;
    /// Parker et al. 1994, Journal of Immunology 152(1):163-175). The matrix branch of ONCO-MHC-001 is a
    /// guarded unit: under the server's default Strict policy the call returns the structured limitation
    /// error instead of a number.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="peptide">The peptide to score.</param>
    /// <param name="matrixLines">The caller-supplied BIMAS coefficient matrix.</param>
    /// <returns>The estimated dissociation half-time in hours.</returns>
    [McpServerTool(Name = "predict_binding_half_life_bimas", Title = "Oncology — Predict Binding Half-Life (BIMAS)", ReadOnly = true, OpenWorld = false)]
    [Description("BIMAS estimate of the HLA dissociation half-time of a peptide: T-half is the final constant times the product of one coefficient per position, with a residue the matrix does not list contributing the neutral 1.00. The matrix is caller-supplied, one line per position, as RESIDUE=VALUE tokens plus an optional CONST=VALUE (BIMAS HLA peptide motif search documentation, NIH/CIT/CBEL; Parker et al. 1994, Journal of Immunology 152(1):163-175). This matrix branch is a guarded unit: under the server's Strict policy the call returns a limitation error rather than a number." + ResearchGrade)]
    public static PredictBindingHalfLifeBimasResult PredictBindingHalfLifeBimas(
        [Description("The peptide to score; one residue per matrix position.")] string peptide,
        [Description("The BIMAS matrix: one line per peptide position with RESIDUE=VALUE tokens, plus an optional CONST=VALUE line; '#' comments and blank lines are skipped.")] string[] matrixLines)
    {
        RequireNotNull(peptide, nameof(peptide));
        RequireNotNull(matrixLines, nameof(matrixLines));

        return new PredictBindingHalfLifeBimasResult(OncologyAnalyzer.PredictBindingHalfLifeBimas(
            peptide, OncologyAnalyzer.LoadScoringMatrix(matrixLines)));
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.LoadIedbSmmMatrix(IEnumerable&lt;string&gt;)</c> and
    /// <c>OncologyAnalyzer.PredictIc50Smm(string, PmhcScoringMatrix)</c>: the IEDB SMM rule
    /// IC50 = 10^(intercept + sum of the per-position contributions) (Peters &amp; Sette 2005, BMC
    /// Bioinformatics 6:132; IEDB <c>mhc_i</c> <c>SMMMatrix</c>). Guarded as the BIMAS tool is.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="peptide">The peptide to score.</param>
    /// <param name="matrixLines">The caller-supplied IEDB-format SMM matrix.</param>
    /// <returns>The predicted IC50 in nM.</returns>
    [McpServerTool(Name = "predict_ic50_smm", Title = "Oncology — Predict IC50 (SMM)", ReadOnly = true, OpenWorld = false)]
    [Description("Stabilized matrix method (SMM) prediction of a peptide's IC50: the matrix is additive on log10(IC50), so IC50 = 10^(intercept + sum of the per-position contributions). The matrix is caller-supplied in the IEDB mhc_i format - a 'NumCols: k' header, one row per standard amino acid and the intercept on the last line (Peters & Sette 2005, BMC Bioinformatics 6:132; IEDB mhc_i SMMMatrix). This matrix branch is a guarded unit: under the server's Strict policy the call returns a limitation error rather than a number." + ResearchGrade)]
    public static PredictIc50SmmResult PredictIc50Smm(
        [Description("The peptide to score; one residue per matrix position.")] string peptide,
        [Description("The SMM matrix in the IEDB mhc_i format: 'NumCols: k', then 20 residue rows of k values, then the intercept.")] string[] matrixLines)
    {
        RequireNotNull(peptide, nameof(peptide));
        RequireNotNull(matrixLines, nameof(matrixLines));

        return new PredictIc50SmmResult(OncologyAnalyzer.PredictIc50Smm(
            peptide, OncologyAnalyzer.LoadIedbSmmMatrix(matrixLines)));
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.PredictAndClassifySmm(string, PmhcScoringMatrix)</c>: the SMM
    /// prediction followed by the IEDB affinity tiers (Peters &amp; Sette 2005; Sette et al. 1994). Guarded
    /// through <c>PredictIc50Smm</c>.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="peptide">The peptide to score.</param>
    /// <param name="matrixLines">The caller-supplied IEDB-format SMM matrix.</param>
    /// <returns>The predicted IC50 and its binding-strength tier.</returns>
    [McpServerTool(Name = "predict_and_classify_smm", Title = "Oncology — Predict and Classify (SMM)", ReadOnly = true, OpenWorld = false)]
    [Description("Stabilized matrix method prediction and classification in one call: the IC50 of IC50 = 10^(intercept + sum of contributions) is graded by the IEDB tiers strong < 50 nM / weak < 500 nM, both strict (Peters & Sette 2005, BMC Bioinformatics 6:132; Sette et al. 1994, Journal of Immunology 153(12):5586-5592). This matrix branch is a guarded unit: under the server's Strict policy the call returns a limitation error rather than a number." + ResearchGrade)]
    public static PredictAndClassifySmmResult PredictAndClassifySmm(
        [Description("The peptide to score; one residue per matrix position.")] string peptide,
        [Description("The SMM matrix in the IEDB mhc_i format: 'NumCols: k', then 20 residue rows of k values, then the intercept.")] string[] matrixLines)
    {
        RequireNotNull(peptide, nameof(peptide));
        RequireNotNull(matrixLines, nameof(matrixLines));

        (double ic50, OncologyAnalyzer.BindingStrength strength) = OncologyAnalyzer.PredictAndClassifySmm(
            peptide, OncologyAnalyzer.LoadIedbSmmMatrix(matrixLines));

        return new PredictAndClassifySmmResult(ic50, strength.ToString());
    }

    #endregion

    #region MHCflurry (ONCO-MHC-001)

    /// <summary>
    /// Delegates to <c>MhcflurryAffinityPredictor.GetPseudosequence(string)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryAffinityPredictor.cs</c>): the bundled
    /// MHCflurry 2.0 <c>allele_sequences.csv</c> table (O'Donnell et al. 2020, Cell Systems 11(1):42-48).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="allele">The MHCflurry allele name, exactly as the table keys it.</param>
    /// <returns>The 37-residue pseudosequence of that allele.</returns>
    [McpServerTool(Name = "mhcflurry_pseudosequence", Title = "Oncology — MHCflurry Pseudosequence", ReadOnly = true, OpenWorld = false)]
    [Description("The 37-residue MHC pseudosequence of an allele from the bundled MHCflurry 2.0 allele-sequence table - the groove-contacting residues the pan-allele network reads instead of the allele name. This is an exact-key lookup: the name must be the MHCflurry name, e.g. HLA-A*02:01 (O'Donnell et al. 2020, Cell Systems 11(1):42-48)." + ResearchGrade)]
    public static MhcflurryPseudosequenceResult MhcflurryPseudosequence(
        [Description("MHCflurry allele name exactly as the bundled table keys it, e.g. HLA-A*02:01.")] string allele)
    {
        RequireSymbol(allele, nameof(allele));

        return new MhcflurryPseudosequenceResult(GetPseudosequence(allele));
    }

    /// <summary>
    /// Delegates to <c>MhcflurryAffinityPredictor.LoadWeightPack(Stream)</c>,
    /// <c>GetPseudosequence(string)</c> and
    /// <c>MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(IReadOnlyList&lt;Network&gt;, string, string)</c>
    /// — the two steps <c>PredictIc50(networks, peptide, allele)</c> performs — and classifies the result with
    /// <c>OncologyAnalyzer.ClassifyBindingAffinity</c>, as <c>PredictAndClassify</c> does: the ported
    /// MHCflurry pan-allele binding-affinity ensemble,
    /// whose IC50 is 50000^(1-x) of the network output and whose ensemble value is the geometric mean
    /// (O'Donnell et al. 2020, Cell Systems 11(1):42-48). The weight pack is read from the caller's
    /// workspace (MCP-WORKSPACE-001): the handle is resolved against
    /// <c>WorkspaceRoot.FromEnvironment()</c>, i.e. the root <c>AddSeqeronWorkspace</c> composes a
    /// <c>WorkspaceContext</c> from, and an unconfigured root or an invalid, out-of-root or missing handle is
    /// a <c>WorkspaceException</c>, which is an <see cref="ArgumentException"/> (Evidence D-6, INV-4).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="weightPackHandle">Workspace handle of the MHCflurry weight pack.</param>
    /// <param name="peptide">The peptide to score.</param>
    /// <param name="allele">The allele name, exclusive with the pseudosequence.</param>
    /// <param name="pseudosequence">A 37-residue pseudosequence, exclusive with the allele.</param>
    /// <returns>The predicted IC50, its tier and the weight pack the prediction used.</returns>
    [McpServerTool(Name = "mhcflurry_predict_ic50", Title = "Oncology — MHCflurry Predict IC50", ReadOnly = true, OpenWorld = false)]
    [Description("MHCflurry pan-allele prediction of a peptide's binding affinity (IC50 in nM) from a weight pack in the caller's workspace: each network scores the encoded peptide against the allele's 37-residue pseudosequence, the IC50 is 50000^(1-output) and the ensemble value is the geometric mean of the networks. Give either an allele name, which is looked up in the bundled allele-sequence table, or a pseudosequence, never both. This is the affinity model only - MHCflurry's presentation and antigen-processing models are not implemented, so the result is not a presentation score (O'Donnell et al. 2020, Cell Systems 11(1):42-48)." + ResearchGrade)]
    public static MhcflurryPredictIc50Result MhcflurryPredictIc50(
        [Description("Workspace handle of the MHCflurry weight pack, relative to the workspace root; required, because the pack is a multi-megabyte binary with no inline form.")] string weightPackHandle,
        [Description("The peptide to score: standard amino acids, of a class I length (8-14).")] string peptide,
        [Description("MHCflurry allele name, e.g. HLA-A*02:01; give this or the pseudosequence, not both.")] string? allele = null,
        [Description("A 37-residue MHC pseudosequence; give this or the allele, not both.")] string? pseudosequence = null)
    {
        RequireNotNull(weightPackHandle, nameof(weightPackHandle));
        RequireNotNull(peptide, nameof(peptide));
        RequireSymbol(weightPackHandle, nameof(weightPackHandle));
        if (string.IsNullOrWhiteSpace(allele) == string.IsNullOrWhiteSpace(pseudosequence))
        {
            throw new ArgumentException(
                "Exactly one of the allele and the pseudosequence is required (Evidence row 13).",
                nameof(allele));
        }

        foreach (char residue in peptide)
        {
            ParseAminoAcid(residue.ToString(), nameof(peptide));
        }

        if (!OncologyAnalyzer.IsValidPeptideLength(peptide.Length, OncologyAnalyzer.MhcClass.ClassI))
        {
            throw new ArgumentException(
                $"A class I peptide has {OncologyAnalyzer.MhcClassIMinPeptideLength} to " +
                $"{OncologyAnalyzer.MhcClassIMaxPeptideLength} residues (got {peptide.Length}).",
                nameof(peptide));
        }

        WorkspaceRoot root = WorkspaceRoot.FromEnvironment();
        FileHandle pack = root.Describe(weightPackHandle);
        IReadOnlyList<MhcflurryAffinityPredictor.Network> networks;
        using (Stream stream = root.OpenRead(weightPackHandle))
        {
            networks = MhcflurryAffinityPredictor.LoadWeightPack(stream);
        }

        double ic50 = allele is { Length: > 0 }
            ? MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(
                networks, peptide, GetPseudosequence(allele))
            : MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(networks, peptide, pseudosequence!);

        return new MhcflurryPredictIc50Result(
            ic50,
            OncologyAnalyzer.ClassifyBindingAffinity(ic50).ToString(),
            new WeightPackHandleItem(pack.Path, pack.Size, pack.Sha256),
            networks.Count);
    }

    #endregion

    #region Argument shaping

    /// <summary>
    /// The bundled MHCflurry table is keyed by the exact MHCflurry allele name, and an unlisted name is a
    /// <see cref="KeyNotFoundException"/>, which no tool-error channel of this server carries. The lookup is
    /// unchanged; only the exception type is translated, with the library's message kept verbatim.
    /// </summary>
    /// <param name="allele">The allele name.</param>
    /// <returns>The 37-residue pseudosequence.</returns>
    /// <exception cref="FormatException">The name is not in the bundled table.</exception>
    private static string GetPseudosequence(string allele)
    {
        try
        {
            return MhcflurryAffinityPredictor.GetPseudosequence(allele);
        }
        catch (KeyNotFoundException exception)
        {
            throw new FormatException(exception.Message, exception);
        }
    }

    /// <summary>Validates that a residue argument is exactly one standard amino-acid letter.</summary>
    /// <param name="value">The residue supplied by the caller (case-insensitive).</param>
    /// <param name="parameterName">Name of the offending parameter, for the error message.</param>
    /// <returns>The upper-case residue.</returns>
    /// <exception cref="ArgumentException">The value is not a single standard amino acid.</exception>
    private static char ParseAminoAcid(string? value, string parameterName)
    {
        const string AminoAcids = "ACDEFGHIKLMNPQRSTVWY";
        if (value is not { Length: 1 } || AminoAcids.IndexOf(char.ToUpperInvariant(value[0])) < 0)
        {
            throw new ArgumentException(
                $"A single standard amino-acid letter ({AminoAcids}) is required (got '{value}').",
                parameterName);
        }

        return char.ToUpperInvariant(value[0]);
    }

    #endregion
}
