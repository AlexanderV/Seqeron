namespace Seqeron.Mcp.Oncology.Tools;

// ================================
// Neoantigens, MHC binding and MHCflurry (ONCO-NEO-001, ONCO-MHC-001)
// ================================

/// <summary>
/// One mutant peptide and its wild-type counterpart. Mirrors
/// <c>OncologyAnalyzer.NeoantigenPeptide</c> (Li et al. 2020, Briefings in Bioinformatics 21(3):1016-1029;
/// Wells et al. 2020, Cell 183(3):818-834). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Length">Peptide length k.</param>
/// <param name="StartPosition">1-based start of the window in the protein.</param>
/// <param name="MutantPeptide">The mutant peptide.</param>
/// <param name="WildTypePeptide">The wild-type peptide of the same window.</param>
/// <param name="MutationOffset">0-based offset of the mutated residue inside the peptide.</param>
public record NeoantigenPeptideItem(
    int Length,
    int StartPosition,
    string MutantPeptide,
    string WildTypePeptide,
    int MutationOffset);

/// <summary>Result of generate_neoantigen_peptides. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Peptides">Every window that spans the mutated residue, shortest length first.</param>
public record GenerateNeoantigenPeptidesResult(IReadOnlyList<NeoantigenPeptideItem> Peptides);

/// <summary>Result of is_valid_peptide_length. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IsValidPeptideLength">Whether the length lies in the class's binding window.</param>
public record IsValidPeptideLengthResult(bool IsValidPeptideLength);

/// <summary>Result of classify_binding_affinity. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="BindingStrength">Binding-strength name: Strong, Weak or NonBinder.</param>
public record ClassifyBindingAffinityResult(string BindingStrength);

/// <summary>Result of classify_binding_rank. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Strength">Binding-strength name: Strong, Weak or NonBinder.</param>
public record ClassifyBindingRankResult(string Strength);

/// <summary>Result of classify_mhc_binding. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Strength">Binding-strength name: Strong, Weak or NonBinder.</param>
public record ClassifyMhcBindingResult(string Strength);

/// <summary>Result of predict_binding_half_life_bimas. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="HalfLife">Estimated dissociation half-time T-half in hours.</param>
public record PredictBindingHalfLifeBimasResult(double HalfLife);

/// <summary>Result of predict_ic50_smm. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Ic50Nm">Predicted IC50 in nM.</param>
public record PredictIc50SmmResult(double Ic50Nm);

/// <summary>Result of predict_and_classify_smm. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Ic50Nm">Predicted IC50 in nM.</param>
/// <param name="Strength">Binding-strength name of that IC50: Strong, Weak or NonBinder.</param>
public record PredictAndClassifySmmResult(double Ic50Nm, string Strength);

/// <summary>Result of mhcflurry_pseudosequence. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Pseudosequence">The 37-residue MHCflurry pseudosequence of the allele.</param>
public record MhcflurryPseudosequenceResult(string Pseudosequence);

/// <summary>Result of mhcflurry_predict_ic50. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Ic50Nm">Predicted ensemble IC50 in nM (affinity only, not presentation).</param>
/// <param name="Strength">Binding-strength name of that IC50: Strong, Weak or NonBinder.</param>
/// <param name="WeightPack">The weight pack the prediction used: its workspace handle, size and SHA-256.</param>
/// <param name="NetworkCount">Number of networks in the ensemble.</param>
public record MhcflurryPredictIc50Result(
    double Ic50Nm,
    string Strength,
    WeightPackHandleItem WeightPack,
    int NetworkCount);

/// <summary>
/// The identity of a file in the caller's workspace. Mirrors <c>FileHandle</c> of
/// <c>Seqeron.Mcp.Workspace</c> (MCP-WORKSPACE-001).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Path">The workspace handle, relative to the workspace root.</param>
/// <param name="Size">File size in bytes.</param>
/// <param name="Sha256">Lower-case hexadecimal SHA-256 of the file's content.</param>
public record WeightPackHandleItem(string Path, long Size, string Sha256);
