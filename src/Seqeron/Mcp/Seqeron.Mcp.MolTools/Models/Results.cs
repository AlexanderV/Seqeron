using Seqeron.Genomics.MolTools;

namespace Seqeron.Mcp.MolTools.Models;

// PrimerDesigner result wrappers
public sealed record TmResult(double Tm);
public sealed record HomopolymerLengthResult(int Length);
public sealed record DinucleotideRepeatResult(int Repeats);
public sealed record HairpinPotentialResult(bool HasHairpin);
/// <summary>primer_dimer output: Primer3 alignment-mode PRIMER_PAIR_COMPL_END (flag, floor, exact) and PRIMER_PAIR_COMPL_ANY.</summary>
public sealed record PrimerDimerResult(bool HasDimer, int ComplementaryBases, double ComplEndScore, double ComplAnyScore = 0.0);
public sealed record ThreePrimeStabilityResult(double DeltaG);
public sealed record PrimerCandidateListResult(IReadOnlyList<PrimerCandidate> Candidates);

/// <summary>
/// design_primers output: the best pair (same fields as <see cref="PrimerPairResult"/>; Primer3 PRIMER_PAIR_0_*)
/// plus <see cref="Pairs"/>, the ranked valid pairs (PRIMER_NUM_RETURN; empty when no pair qualifies). With a mispriming
/// library, <c>LibraryMispriming</c>/<c>LibraryMisprimingName</c> are PRIMER_PAIR_0_LIBRARY_MISPRIMING (score, entry).
/// </summary>
public sealed record DesignPrimersResult(
    PrimerCandidate? Forward,
    PrimerCandidate? Reverse,
    bool IsValid,
    string Message,
    int ProductSize,
    double? PairPenalty,
    double? ProductTm,
    double? ComplAnyTh,
    double? ComplEndTh,
    ProbeDesigner.Primer3Probe? InternalOligo,
    IReadOnlyList<PrimerPairResult> Pairs,
    double? ComplAny = null,
    double? ComplEnd = null,
    double? LibraryMispriming = null,
    string? LibraryMisprimingName = null,
    double? TemplateMispriming = null);

// RestrictionAnalyzer result wrappers
public sealed record EnzymeLookupResult(
    RestrictionEnzyme? Enzyme,
    string? OverhangSequence = null,
    IReadOnlyList<string>? Equischizomers = null,
    IReadOnlyList<string>? Neoschizomers = null);
public sealed record EnzymeListResult(IReadOnlyList<RestrictionEnzyme> Enzymes);
public sealed record RestrictionSiteListResult(IReadOnlyList<RestrictionSite> Sites);
// The raw IUPAC pattern scan under find_restriction_sites: 0-based start indices on the given
// strand only, ascending, overlaps included (review 2026-09 B08 H27/H28).
public sealed record PatternOccurrencesResult(IReadOnlyList<int> Positions);
public sealed record DigestResult(IReadOnlyList<DigestFragment> Fragments);
public sealed record PartialDigestResult(IReadOnlyList<PartialDigestFragment> Fragments);
// CompatibleEnd is Enzyme1's own overhang window ("blunt" for a blunt pair); End2 is Enzyme2's.
// They are the same string whenever the two windows intersect directly, and differ for the 12 REBASE
// pairs that anneal only through the reverse complement — all GN against CN (review 2026-09 B08 H30).
public sealed record EnzymeCompatibilityPair(
    string Enzyme1, string Enzyme2, string CompatibleEnd, string? End2 = null);
// TotalPairs / Truncated are reported by the all-pairs listing only (null, hence omitted, for the per-enzyme form).
public sealed record CompatibleEnzymesResult(
    IReadOnlyList<EnzymeCompatibilityPair> Pairs, int? TotalPairs = null, bool? Truncated = null);
// CompatibleEnd is the FIRST enzyme's own overhang window, End2 the second's; see
// EnzymeCompatibilityPair (review 2026-09 B08 H30). Both null when the pair is incompatible.
public sealed record EnzymeCompatibilityResult(
    bool Compatible, string? CompatibleEnd = null, string? End2 = null);

// CodonUsageAnalyzer result wrappers
public sealed record CodonCountsResult(Dictionary<string, int> Counts);
public sealed record RscuResult(Dictionary<string, double> Rscu);
public sealed record CaiResult(double Cai);
public sealed record EncResult(double Enc, bool Calculable)
{
    /// <summary>Back-compatible constructor: a calculated Nc is never 0 (0 = not calculable).</summary>
    public EncResult(double Enc) : this(Enc, Enc > 0) { }
}

// CodonOptimizer input/output wrappers
/// <summary>
/// Caller-supplied codon usage table for codon-optimizer tools. Either supply a
/// preset id (<c>EColiK12</c>, <c>Yeast</c>, <c>Human</c>) or a custom inline table
/// with RNA-alphabet codons (U, not T). When both are present, <c>Preset</c> wins.
/// </summary>
public sealed record CodonUsageTableInput(
    string? Preset = null,
    string? OrganismName = null,
    Dictionary<string, double>? CodonFrequencies = null);

public sealed record CodonChange(int Position, string Original, string Optimized);

public sealed record OptimizationResultDto(
    string OriginalSequence,
    string OptimizedSequence,
    string ProteinSequence,
    double OriginalCAI,
    double OptimizedCAI,
    double GcContentOriginal,
    double GcContentOptimized,
    int ChangedCodons,
    IReadOnlyList<CodonChange> Changes);

public sealed record OptimizedSequenceResult(string OptimizedSequence);

public sealed record RareCodon(int Position, string Codon, string AminoAcid, double Frequency);
public sealed record RareCodonsResult(IReadOnlyList<RareCodon> RareCodons);

public sealed record MinMaxWindowDto(int WindowStartCodon, double PercentMinMax);
public sealed record MinMaxProfileResult(IReadOnlyList<MinMaxWindowDto> Windows);

public sealed record RareCodonClusterDto(int StartCodon, int EndCodon, int RareCount);
public sealed record RareCodonClustersResult(IReadOnlyList<RareCodonClusterDto> Clusters);

/// <summary>One conserved rare-codon cluster of a codon alignment (Sherlocc 1.0 stage 3; 0-based inclusive columns).</summary>
public sealed record ConservedRareCodonClusterDto(int StartColumn, int EndColumn, int PauseCount, double MeanUsage, int MiddlePoint);

/// <summary>find_conserved_rare_codon_clusters output (mirrors <see cref="CodonOptimizer.SherloccResult"/>).</summary>
public sealed record ConservedRareCodonClustersResult(
    int SequenceCount,
    int AlignmentLength,
    IReadOnlyList<double?> ColumnAverages,
    IReadOnlyList<int> ColumnUsageCounts,
    IReadOnlyList<int> PauseColumns,
    IReadOnlyList<ConservedRareCodonClusterDto> Clusters,
    int TotalClusterLength,
    double ClusterFraction,
    double? MeanClusterUsage);

public sealed record SimilarityResult(double Similarity);

public sealed record CodonUsageTableDto(
    string OrganismName,
    Dictionary<string, double> CodonFrequencies,
    Dictionary<string, string> CodonToAminoAcid);

// CrisprDesigner result wrappers
public sealed record PamSitesResult(IReadOnlyList<global::Seqeron.Genomics.MolTools.PamSite> Sites);
public sealed record GuideRnasResult(IReadOnlyList<global::Seqeron.Genomics.MolTools.GuideRnaCandidate> Guides);
public sealed record OffTargetsResult(IReadOnlyList<global::Seqeron.Genomics.MolTools.OffTargetSite> OffTargets);
public sealed record SpecificityResult(double Specificity);
public sealed record OnTargetScoreResult(double Score);

// ProbeDesigner result wrappers
public sealed record ProbesResult(IReadOnlyList<global::Seqeron.Genomics.MolTools.ProbeDesigner.Probe> Probes);
public sealed record Primer3ProbesResult(IReadOnlyList<global::Seqeron.Genomics.MolTools.ProbeDesigner.Primer3Probe> Probes);
public sealed record MolecularBeaconResult(global::Seqeron.Genomics.MolTools.ProbeDesigner.Probe? Probe);
public sealed record OligoAnalysisResult(double? Tm, double GcContent, double MolecularWeight, double ExtinctionCoefficient);
public sealed record ExtinctionCoefficientResult(double ExtinctionCoefficient);
public sealed record ConcentrationResult(double ConcentrationMicromolar);

// MRNA-LINKER-001 / MRNA-SIGNAL-001 result wrappers (research-grade, alpha, not for clinical or diagnostic use)
public sealed record SpanDto(int Start, int End);
public sealed record EpitopeLinkerDto(string Sequence, string LinkerClass, string Source);
public sealed record LinkerCatalogueResult(IReadOnlyList<EpitopeLinkerDto> Linkers, IReadOnlyList<string> PvacvectorDefaultSpacers);
public sealed record LinkerSequenceResult(string Sequence);
public sealed record LinkedConstructResult(string Sequence, IReadOnlyList<SpanDto> EpitopeSpans, IReadOnlyList<SpanDto> LinkerSpans);
public sealed record JunctionKmerDto(int Start, int Length, string Peptide);
public sealed record JunctionKmersResult(IReadOnlyList<JunctionKmerDto> Kmers);
public sealed record SignalConstructResult(string Protein, int SignalPeptideLength, int PayloadStart, int PayloadEnd, int? MitdStart, int? MitdEnd);

// MRNA-UTR-001 result wrappers (research-grade, alpha, not for clinical or diagnostic use)
public sealed record UtrSegmentDto(string Name, int Start, int End, string Reference, int Identities, int AlignedLength);
public sealed record UtrElementDto(string Id, string Part, string Sequence, string Source, IReadOnlyList<UtrSegmentDto> Segments);
public sealed record UtrLibraryResult(IReadOnlyList<UtrElementDto> Elements);
public sealed record KozakContextDto(int AugIndex, string Context, string? MinusThree, string? PlusFour, string Strength, int ConsensusMatches, int NodererMotifMatches);
public sealed record UpstreamAugDto(int Start, int Frame, int? StopEnd, string Kind, KozakContextDto Context);
public sealed record FivePrimeStructureDto(double MfeUtr, string DotBracketUtr, double MfeWithCdsHead, string DotBracketWithCdsHead, int CdsHeadLength, string Risk);
public sealed record FivePrimeUtrResult(string Utr, KozakContextDto Kozak, IReadOnlyList<UpstreamAugDto> UpstreamAugs, FivePrimeStructureDto Structure);
public sealed record MiRnaInput(string Name, string Sequence);
public sealed record MiRnaSiteDto(int Start, int End, string Type, string TargetSequence, int SeedMatchLength, double Score, double? ContextScore);
public sealed record MiRnaSiteScreenDto(string MiRnaName, IReadOnlyList<MiRnaSiteDto> Sites);
public sealed record MiRnaScreenResult(IReadOnlyList<MiRnaSiteScreenDto> Screens);
public sealed record TargetSiteDesignResult(string Sequence, int Copies, int Length);

// MRNA-IMMUNOSTIM-001 result wrappers (research-grade, alpha, not for clinical or diagnostic use)
public sealed record ImmunostimMotifDto(string Motif, string Source, int Start, int Length);
public sealed record UridineProfileDto(int Length, int Uridines, double UridineFraction, double UnmodifiedUridines, double GuFraction, bool Tlr78SsRnaChannelActive);
public sealed record DsRnaProfileDto(string Structure, int LongestUninterruptedHelix, int LongestHelixStart, int ThreePrimeTerminalHelix, int FivePrimePartner, int FivePrimeThreePrimeOverhang, double PairedFraction);
public sealed record CpgProfileDto(int CgCount, double? ObservedExpected, IReadOnlyList<int> KriegHexamerStarts, bool Tlr9RelevantToRna);
public sealed record ImmunostimProfileResult(
    IReadOnlyList<ImmunostimMotifDto> Motifs,
    UridineProfileDto Uridines,
    DsRnaProfileDto DsRna,
    CpgProfileDto Cpg,
    bool RigI5pppRisk,
    bool ThreePrimeExtensionHazard,
    bool HelixAtLeast30,
    bool HelixAtLeast40,
    bool HelixAtLeast500,
    string Risk,
    IReadOnlyList<string> Notes);
