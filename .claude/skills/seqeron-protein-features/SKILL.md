---
name: seqeron-protein-features
description: >-
  Predict features of a PROTEIN sequence with Seqeron (MCP tools OR the C# API).
  Use for intrinsic disorder / IDRs (TOP-IDP) and MoRFs, signal-peptide
  prediction + cleavage site, transmembrane helices & membrane topology,
  coiled-coil regions, protein domains, PROSITE / common protein motifs,
  protein low-complexity (SEG) regions, and Kyte–Doolittle hydrophobicity
  profiles. Triggers: "predict disorder in this protein", "find the intrinsically
  disordered regions", "find the signal peptide / where is it cleaved",
  "transmembrane regions of this protein / membrane topology", "coiled-coil
  prediction", "what domains / PROSITE motifs are in this protein",
  "hydrophobicity plot", "is this residue disorder-promoting". Input is an
  AMINO-ACID sequence. Server: analysis.
allowed-tools: Read, Bash, Grep, Glob
---

# seqeron-protein-features — disorder/IDRs, signal peptide, TM, coiled-coil, domains/motifs, hydrophobicity

Routing + orchestration skill for the **protein-feature-prediction** family on the **Analysis** server
(backing classes `DisorderPredictor.*`, `ProteinMotifFinder.*`, plus `SequenceStatistics` for the
hydrophobicity profile). Input is always a **protein (amino-acid) sequence**. It picks the right tool and
gives a **dual-mode** recipe (MCP tool call **and** the equivalent `Seqeron.Genomics` C# `Method ID`).

- **Rigor is delegated.** Tool-only computation, envelope, provenance, cross-check, coordinate reporting,
  and the alpha / not-for-clinical caveat are owned by **[`bio-rigor`](../bio-rigor/SKILL.md)** — it applies
  by default; do not restate its rules.
- **Don't know a tool name?** Use **[`seqeron-discovery`](../seqeron-discovery/SKILL.md)**
  (`python3 scripts/skills/find-tool.py <kw> --server analysis`) — never guess.
- **Point, don't duplicate.** Full I/O schemas live in `docs/mcp/tools/analysis/<tool>.md`; algorithm
  invariants in `docs/algorithms/ProteinPred/` + `docs/algorithms/ProteinMotif/`. This skill links, it does not copy.

## Scope boundary — protein features vs DNA annotation

This skill OWNS the **protein-SEQUENCE** feature family. The overloaded **[`bio-annotation`](../bio-annotation/SKILL.md)**
name-drops it but its real subject is **DNA-shaped** annotation. Route by input:

- **PROTEIN input → here.** Disorder, MoRFs, signal peptide, TM helices, coiled-coils, protein domains,
  **protein** PROSITE / common motifs, protein SEG low-complexity, hydrophobicity.
- **DNA/RNA input → `bio-annotation`.** ORFs/genes/promoters, variants, **DNA** motifs (exact/degenerate/PWM,
  `MotifFinder.*`), **nucleotide** low-complexity/DUST (`SequenceComplexity.*`), repeats, k-mers, splicing,
  methylation, RNA structure. Do **not** confuse `ProteinMotifFinder.FindMotifByProsite` (protein, here) with
  the DNA motif tools there. If you only have DNA, translate to protein first via `bio-qc` (`translate`) before entering this skill.

## Decision guide — which tool for which question

| Question (protein input) | Tool ([MCP] / `Method ID`) |
|---|---|
| Per-residue disorder + IDRs + disorder content (TOP-IDP) | `predict_disorder` / `DisorderPredictor.PredictDisorder` (regions carry `scoreMargin` + MobiDB-lite `flavor`; no confidence) |
| Molecular-recognition features within disorder | `predict_morfs` / `DisorderPredictor.PredictMoRFs` |
| Disorder flavor classes / sub-regions (MobiDB-lite) | `classify_disorder_flavor`, `disorder_flavor_subregions` / `DisorderPredictor` |
| IUPred2 / IUPred3 / ANCHOR2 profiles, globular domains, redox regions (licensed tables) | `predict_iupred2_long`, `predict_iupred2_short`, `predict_iupred2_glob`, `predict_iupred3`, `predict_iupred3_glob`, `predict_iupred3_redox`, `predict_anchor2`, `predict_morfs_anchor2` / `DisorderPredictor` |
| MoRFchibi 2.0 MoRF propensity (caller's MC2 weights) | `predict_morfchibi` / `DisorderPredictor.PredictMoRFchibi` |
| metapredict V1 / V2 / V3 per-residue disorder score (caller's network file) | `predict_disorder_metapredict` / `DisorderPredictor.PredictMetapredict` |
| ESpritz-D / -N / -X disorder (caller's ESpritz files) | `predict_espritz` / `DisorderPredictor.PredictEspritz` |
| metapredict disorder domains (IDRs vs folded domains of a score profile or of the metapredict network score) | `predict_disorder_domains` / `DisorderPredictor.PredictDisorderDomains` · `.PredictMetapredictDomains` |
| metapredict predicted pLDDT (caller's V1 / V2 network) | `predict_plddt` / `DisorderPredictor.PredictPlddt` |
| FoldIndex (Uversky charge-hydropathy) / IsUnstruct (Ising) disorder | `predict_foldindex`, `predict_isunstruct` / `DisorderPredictor.PredictFoldIndex` · `.PredictIsUnstruct` |
| DynaMine S2 order parameters / PPII, coil, sheet, helix propensities; RONN disorder (bundled model data) | `predict_dynamine`, `predict_ronn` / `DisorderPredictor.PredictDynaMine` · `.PredictRonn` |
| metapredict predict_all, percent_disorder, FASTA batch | `predict_metapredict_all`, `percent_disorder`, `predict_disorder_metapredict_fasta`, `predict_plddt_fasta` |
| MobiDB-lite consensus (8 predictors) and its members | `predict_mobidb_lite_consensus`, `predict_globplot`, `predict_iupred1`, `predict_disembl` / `DisorderPredictor` |
| Single amino-acid disorder propensity / is-promoting | `disorder_propensity` · `is_disorder_promoting` / `DisorderPredictor.GetDisorderPropensity` · `.IsDisorderPromoting` |
| Protein low-complexity (SEG) — from the disorder engine | `predict_low_complexity_seg` / `DisorderPredictor.PredictLowComplexityRegions` |
| Protein low-complexity (SEG) — from the motif engine | `find_protein_low_complexity_regions` / `ProteinMotifFinder.FindLowComplexityRegions` |
| N-terminal signal peptide + cleavage site | `predict_signal_peptide` / `ProteinMotifFinder.PredictSignalPeptide` |
| All cleavage sites above a score, best first | `find_signal_peptide_cleavage_sites` / `ProteinMotifFinder.FindSignalPeptideCleavageSites` |
| Transmembrane helices + membrane topology | `predict_transmembrane_helices` (`method="toppred"` for topology) / `ProteinMotifFinder.PredictTransmembraneHelices`, `.PredictMembraneTopology` |
| Coiled-coil regions (COILS, MTIDK / MTK) | `predict_coiled_coils` / `ProteinMotifFinder.PredictCoiledCoils` |
| COILS score, probability and heptad position per residue | `coiled_coil_profile` / `ProteinMotifFinder.PredictCoiledCoilProfile` |
| Protein domains — SH3, PDZ, WD40 (Pfam profile HMM) | `find_protein_domains_hmm` / `ProteinMotifFinder.FindDomainHitsByHmm` |
| Protein domains — any other family, from a Pfam / HMMER3 profile you supply | `hmmsearch` (`cutoff="ga"`) / `Plan7ProfileHmm.HmmSearch` |
| Protein domains — C2H2 zinc finger, kinase ATP site, P-loop, WD signature (PROSITE pattern) | `find_protein_domains` / `ProteinMotifFinder.FindDomains` |
| Common protein sequence motifs | `find_protein_motifs` / `ProteinMotifFinder.FindCommonMotifs` |
| All PROSITE patterns and profiles, from a `prosite.dat` file you supply | `scan_prosite_database` (`skipFrequent=true`) / `ProteinMotifFinder.ReadPrositeEntries` + `.FindPrositeEntryMatches` (patterns), `.FindPrositeProfileMatches` (profiles) |
| One generalized profile you supply as text (pftools `.prf` / PROSITE `MATRIX` entry) | `scan_prosite_profile` / `ProteinMotifFinder.ReadPrositeProfile` + `PrositeProfile.FindMatches` |
| Scan a PROSITE pattern in a protein | `find_motif_by_prosite` / `ProteinMotifFinder.FindMotifByProsite` |
| Compile a PROSITE pattern → regex | `prosite_to_regex` / `ProteinMotifFinder.ConvertPrositeToRegex` |
| How many random hits a PROSITE pattern has | `prosite_expected_matches` / `ProteinMotifFinder.ExpectedRandomMatches` |
| Kyte–Doolittle hydrophobicity profile | `hydrophobicity_profile` / `SequenceStatistics.CalculateHydrophobicityProfile` |

**Envelope note.** `predict_disorder` is **not guarded**: the uncalibrated per-region `confidence` and the heuristic
composition labels of the old DISORDER-REGION-001 branch were deleted (F85/F108); regions now carry only sourced
attributes (`scoreMargin`, `flavor`). See the note below.

## Canonical dual-mode pipelines

Coordinates: protein positions are **0-based residue indices**; regions are `[start,end]` inclusive per the
tool doc. Exception: `hmmsearch` reports 1-based inclusive coordinates, as HMMER does. Report the base explicitly.

### (a) Disorder + IDRs → MoRFs (intrinsic-disorder characterization)
1. **[MCP]** `predict_disorder`(sequence, windowSize?=21, disorderThreshold?=0.542, minRegionLength?=1) → `residuePredictions`, `disorderedRegions[{start,end,meanScore,regionType,scoreMargin,flavor}]`, `overallDisorderContent`, `meanDisorderScore`. `scoreMargin` = meanScore − 0.542 (Campen 2008 cut-off, no calibration); `flavor` = MobiDB-lite 3.0 / Das-Pappu class (`regionType` is its name).
2. **[MCP]** `predict_morfs`(sequence, minLength?=10, maxLength?=25) → MoRF intervals within disordered context.
- **[C# API]** `DisorderPredictor.PredictDisorder(...)` → `.PredictMoRFs(...)`.
- **Envelope:** none guarded - report region **boundaries**, `scoreMargin`, `flavor` and `overallDisorderContent`; no confidence value is produced. For per-residue calls with other predictors use `predict_iupred*`, `predict_espritz`, `predict_disorder_metapredict`, `predict_mobidb_lite_consensus`.
- **Cross-check:** an IDR should overlap a hydrophobicity **minimum** from pipeline (e) and (usually) a protein SEG low-complexity region.

### (b) Membrane / secretion topology → signal peptide + TM helices
1. **[MCP]** `predict_signal_peptide`(proteinSequence, prokaryote?=false, searchLength=40) → signal-peptide presence + cleavage site.
2. **[MCP]** `predict_transmembrane_helices`(proteinSequence, windowSize?=19, threshold?=1.6) → TM segments; add `method="toppred"` for in/out topology (check `topologiesTruncated`; cutoffs, window and loop length are parameters).
- **[C# API]** `ProteinMotifFinder.PredictSignalPeptide(...)` → `.PredictTransmembraneHelices(...)`.
- **Cross-check:** each TM segment should sit on a hydrophobicity **peak** from pipeline (e); a called signal peptide occupies the N-terminus and should not be double-counted as TM1.

### (c) Structural / functional motifs → coiled-coils + domains + PROSITE
1. **[MCP]** `predict_coiled_coils`(proteinSequence, windowSize?=28 (14/21/28), threshold?=0.5, weightCorePositions?) → coiled-coil intervals + probability; confirm charged or Gln-rich hits with `weightCorePositions=true`.
2. **[MCP]** `find_protein_domains_hmm`(proteinSequence) → SH3 / PDZ / WD40 domains with E-values; `find_protein_domains`(proteinSequence) → PROSITE-pattern domains; `hmmsearch`(hmmText, targets, cutoff="ga") → any Pfam family; `find_protein_motifs`(proteinSequence) → common motifs; `scan_prosite_database`(proteinSequence, databasePath, skipFrequent=true) → every PROSITE pattern (`hits`) and profile (`profileHits`) of a local `prosite.dat`.
3. **[MCP]** targeted PROSITE: `find_motif_by_prosite`(proteinSequence, prositePattern, motifName?) → hits; `prosite_to_regex`(prositePattern) inspects the compiled regex first; `prosite_expected_matches`(prositePattern, residueCount=protein length) tells how many hits chance alone gives.
- **[C# API]** `ProteinMotifFinder.PredictCoiledCoils(...)` · `.FindDomainHitsByHmm(...)` · `.FindDomains(...)` · `Plan7ProfileHmm.ParseAll(...)` + `.HmmSearch(...)` · `ProteinMotifFinder.FindCommonMotifs(...)` · `.FindMotifByProsite(...)` · `.ConvertPrositeToRegex(...)`.
- **Cross-check:** confirm a PROSITE hit's residue span against `prosite_to_regex` before interpreting.

### (d) Protein low-complexity (SEG) masking before motif interpretation
1. **[MCP]** `predict_low_complexity_seg`(sequence, triggerWindow?=12, triggerThreshold?=2.2, extensionThreshold?=2.5, minLength?=1) **or** `find_protein_low_complexity_regions`(proteinSequence, windowSize?=12, triggerComplexity?=2.2, extensionComplexity?=2.5) → SEG intervals.
- **[C# API]** `DisorderPredictor.PredictLowComplexityRegions(...)` **or** `ProteinMotifFinder.FindLowComplexityRegions(...)`.
- Both are protein SEG. Use as a filter: down-weight domain/PROSITE hits that fall inside SEG regions (compositionally biased, prone to spurious matches).

### (e) Hydrophobicity profile (supporting evidence)
1. **[MCP]** `hydrophobicity_profile`(proteinSequence, windowSize?=9) → per-window Kyte–Doolittle score.
- **[C# API]** `SequenceStatistics.CalculateHydrophobicityProfile(...)`.
- Feeds cross-checks: peaks corroborate TM helices (b); troughs corroborate IDRs (a).

## Envelope — no guarded unit in this family

- **DISORDER-REGION-001** is a historical catalog entry (`LimitationPolicy`, Permissive-only). Its branch no longer
  exists in code: the heuristic per-region `confidence` (a rescaled margin) and the 0.25-cut-off composition labels
  were deleted (`PredictDisorderLegacyHeuristics`, `DisorderedRegion.Confidence` removed, audit F85/F108), so
  `predict_disorder` / `DisorderPredictor.PredictDisorder` / `PredictDisorderRegions` run under **every** limitation
  mode and never throw `SeqeronLimitationException`. Nothing in this family is guarded. No calibrated disorder
  confidence exists in any published predictor, so report the sourced fields only: region boundaries
  (TOP-IDP threshold, Campen 2008), `scoreMargin`, `flavor` (MobiDB-lite 3.0) and `overallDisorderContent`; do not
  invent a confidence. (The orphaned catalog entry is an open request to the LimitationPolicy owner, R3-Q2.)

## End-to-end grounded example — "characterize this protein"

**Task.** Given one protein sequence, (1) map intrinsically disordered regions, (2) test for a signal peptide,
(3) find transmembrane helices, (4) call coiled-coils + domains, (5) mask protein low-complexity, (6) profile
hydrophobicity to corroborate (1) and (3).

Tool / `Method ID` chain (MCP names; C# path in parentheses):
1. `predict_disorder`(sequence) → `disorderedRegions` (report boundaries, `scoreMargin`, `flavor` + `overallDisorderContent`). (`DisorderPredictor.PredictDisorder`)
2. `predict_signal_peptide`(proteinSequence, prokaryote=false, searchLength=40) → N-terminal signal + cleavage site. (`ProteinMotifFinder.PredictSignalPeptide`)
3. `predict_transmembrane_helices`(proteinSequence, threshold=1.6) → TM segments (`method="toppred"` adds topology). (`ProteinMotifFinder.PredictTransmembraneHelices`)
4. `predict_coiled_coils`(proteinSequence) + `find_protein_domains_hmm`(proteinSequence) + `find_protein_domains`(proteinSequence) → coiled-coil + domain calls. (`ProteinMotifFinder.PredictCoiledCoils` / `.FindDomainHitsByHmm` / `.FindDomains`)
5. `find_protein_low_complexity_regions`(proteinSequence) → SEG intervals to down-weight motif hits. (`ProteinMotifFinder.FindLowComplexityRegions`)
6. `hydrophobicity_profile`(proteinSequence, windowSize=9) → peaks over TM (step 3), troughs over IDRs (step 1). (`SequenceStatistics.CalculateHydrophobicityProfile`)

```
Provenance
1) predict_disorder(sequence) → disorderedRegions [0-based; start,end,meanScore,scoreMargin,flavor], overallDisorderContent
2) predict_signal_peptide(proteinSequence, prokaryote=false, searchLength=40) → signal peptide + cleavage site
3) predict_transmembrane_helices(proteinSequence, threshold=1.6) → TM segments (`method="toppred"` adds topology)
4) predict_coiled_coils(proteinSequence); find_protein_domains_hmm(proteinSequence); find_protein_domains(proteinSequence) → coiled-coil + domains
5) find_protein_low_complexity_regions(proteinSequence) → SEG intervals (mask/down-weight)
6) hydrophobicity_profile(proteinSequence, windowSize=9) → peaks corroborate TM (3), troughs corroborate IDRs (1)
Coordinates: 0-based residue indices; regions [start,end] inclusive. Units: normalized scores / bits / kcal-scale KD.
Envelope: none guarded (DISORDER-REGION-001 confidence branch removed; no confidence value is produced).
Caveat: alpha software; not for clinical use — independently validate before any decision use.
```

## Reference

- **Tool map (this family's protein tools, one-liners + Method ID + doc) — the curated index (no generated slice):** [`reference/tool-map.md`](reference/tool-map.md)
- **Fuller recipes + parameter guidance + envelope note:** [`reference/pipelines.md`](reference/pipelines.md)
- **Algorithm background (invariants/formulas — link, don't copy):**
  [`Disorder_Prediction.md`](../../../docs/algorithms/ProteinPred/Disorder_Prediction.md) ·
  [`Disordered_Region_Detection.md`](../../../docs/algorithms/ProteinPred/Disordered_Region_Detection.md) ·
  [`MoRF_Prediction.md`](../../../docs/algorithms/ProteinPred/MoRF_Prediction.md) ·
  [`Signal_Peptide_Prediction.md`](../../../docs/algorithms/ProteinMotif/Signal_Peptide_Prediction.md) ·
  [`Transmembrane_Helix_Prediction.md`](../../../docs/algorithms/ProteinMotif/Transmembrane_Helix_Prediction.md) ·
  [`Coiled_Coil_Prediction.md`](../../../docs/algorithms/ProteinMotif/Coiled_Coil_Prediction.md) ·
  [`Domain_Prediction.md`](../../../docs/algorithms/ProteinMotif/Domain_Prediction.md) ·
  [`PROSITE_Pattern_Matching.md`](../../../docs/algorithms/ProteinMotif/PROSITE_Pattern_Matching.md) ·
  [`Low_Complexity_Region_Detection.md`](../../../docs/algorithms/ProteinMotif/Low_Complexity_Region_Detection.md)
- **Operating envelope:** [`LIMITATIONS.md`](../../../docs/Validation/LIMITATIONS.md) (no guarded unit in this family; DISORDER-REGION-001 is a historical catalog entry).
- **Cross-cutting:** [`bio-rigor`](../bio-rigor/SKILL.md) (rigor guardrail) ·
  [`seqeron-discovery`](../seqeron-discovery/SKILL.md) (tool lookup) ·
  [`bio-annotation`](../bio-annotation/SKILL.md) (DNA-shaped annotation & DNA motifs — overlap boundary above).
