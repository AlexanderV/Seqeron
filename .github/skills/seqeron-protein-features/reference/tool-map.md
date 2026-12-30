# seqeron-protein-features — tool map (protein-feature family)

Server: **analysis**. Backing classes: `DisorderPredictor.*` (intrinsic disorder / MoRFs / propensity /
SEG), `ProteinMotifFinder.*` (signal peptide / TM / coiled-coil / domains / motifs / PROSITE / SEG), and
`SequenceStatistics` for the hydrophobicity profile. Input is always a **protein (amino-acid) sequence**.

> This skill is **not** in `domain-map.json`, so there is **no** generated `_generated/tools.md`. This
> curated table **is** the index. Verify every schema in `docs/mcp/tools/analysis/<tool>.md` before use.
>
> Scope: PROTEIN features only. DNA motifs (`MotifFinder.*`), nucleotide low-complexity/DUST
> (`SequenceComplexity.*`), and DNA/RNA annotation live in [`bio-annotation`](../../bio-annotation/SKILL.md) — not here.
>
> Coordinates: 0-based residue indices; regions `[start,end]` inclusive per the tool doc.

## Intrinsic disorder — `DisorderPredictor.*`

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `predict_disorder` | `DisorderPredictor.PredictDisorder` | TOP-IDP per-residue disorder + IDRs (`start,end,meanScore,regionType,scoreMargin,flavor`) + `overallDisorderContent`. Not guarded (confidence removed, F85/F108). | `predict_disorder.md` |
| `predict_morfs` | `DisorderPredictor.PredictMoRFs` | Molecular-recognition features within disordered context (`minLength`/`maxLength`). | `predict_morfs.md` |
| `classify_disorder_flavor` | `DisorderPredictor.ClassifyRegionFlavorMobiDbLite` | MobiDB-lite 3.0 disorder flavor of a whole region's sequence (Necci 2020; Das & Pappu 2013 charge classes): Polyampholyte, PositivePolyelectrolyte, NegativePolyelectrolyte, CysteineRich, ProlineRich, GlycineRich, Polar or WeaklyCharged. | `classify_disorder_flavor.md` |
| `disorder_flavor_subregions` | `DisorderPredictor.PredictFlavorSubregionsMobiDbLite` | MobiDB-lite disorder-flavor sub-regions (7-residue window, morphology, runs >= 10; release V3 or V4) inside disordered regions. | `disorder_flavor_subregions.md` |
| `predict_iupred2_long` | `DisorderPredictor.PredictIupred2Long` | IUPred2 (long) per-residue disorder probability (energy estimation, IUPred2A iupred2a_lib). | `predict_iupred2_long.md` |
| `predict_anchor2` | `DisorderPredictor.PredictAnchor2` | ANCHOR2 (Meszaros 2018) per-residue probability of a disordered binding region. | `predict_anchor2.md` |
| `predict_morfs_anchor2` | `DisorderPredictor.PredictMoRFsAnchor2` | Disordered binding regions: maximal runs with ANCHOR2 probability > 0.5 (0-based inclusive; score = mean probability). | `predict_morfs_anchor2.md` |
| `predict_iupred2_short` | `DisorderPredictor.PredictIupred2Short` | IUPred2 (short) per-residue disorder probability for short disordered segments (IUPred2A iupred2a_lib mode 'short': neighbourhood 1-25, padded smoothi | `predict_iupred2_short.md` |
| `predict_iupred2_glob` | `DisorderPredictor.PredictIupred2Glob` | IUPred2 'glob' mode: per-residue disorder probability plus the globular domains (smoothed energy > 0.3, merged across gaps < 45, length >= 35; 0-based | `predict_iupred2_glob.md` |
| `predict_iupred3` | `DisorderPredictor.PredictIupred3` | IUPred3 (Erdos & Dosztanyi 2021) per-residue disorder probability: mode Long, Short or Glob, post-smoothing None, Medium (Savitzky-Golay window 19, or | `predict_iupred3.md` |
| `predict_iupred3_glob` | `DisorderPredictor.PredictIupred3Glob` | IUPred3 glob mode: smoothed per-residue scores plus the globular domains of the unsmoothed glob profile | `predict_iupred3_glob.md` |
| `predict_iupred3_redox` | `DisorderPredictor.PredictIupred3Redox` | IUPred3 redox mode: the long-disorder profile with cysteines read as serine (reduced state) and the redox-sensitive regions where that profile exceeds | `predict_iupred3_redox.md` |
| `predict_morfchibi` | `DisorderPredictor.PredictMoRFchibi` | MoRFchibi 2.0 (MC2, Malhis & Gsponer) per-residue MoRF propensity: ensemble of four convolutional networks with prior correction and 5-point smoothing | `predict_morfchibi.md` |
| `predict_globplot` | `DisorderPredictor.PredictGlobPlot` | GlobPlot (Linding 2003) disorder score as run by MobiDB-lite: Russell/Linding propensity running sum differentiated by a TISEAN Savitzky-Golay filter  | `predict_globplot.md` |
| `predict_iupred1` | `DisorderPredictor.PredictIupred1` | IUPred 1.0 long or short as run by MobiDB-lite (iupred_string), 4-decimal scores | `predict_iupred1.md` |
| `predict_disembl` | `DisorderPredictor.PredictDisEmbl` | DisEMBL 1.4 hot loops and REM465 scores as run by MobiDB-lite (neural networks + Savitzky-Golay 8, clipped at 0) | `predict_disembl.md` |
| `predict_mobidb_lite_consensus` | `DisorderPredictor.PredictMobiDbLiteConsensus` | MobiDB-lite long-disorder consensus: >= 5 of 8 predictors (DisEMBL hot loops and REM465, ESpritz-D/-N/-X, GlobPlot, IUPred long/short) agree, morpholo | `predict_mobidb_lite_consensus.md` |
| `predict_disorder_metapredict` | `DisorderPredictor.PredictMetapredict` | metapredict V1 / V2 / V3 per-residue consensus-disorder score (bidirectional LSTM, caller's network file from the metapredict package), clipped to [0,1] | `predict_disorder_metapredict.md` |
| `predict_espritz` | `DisorderPredictor.PredictEspritz` | ESpritz-D / -N / -X (BRNN 3.01 ensemble, caller's ESpritz files): per-residue score, MobiDB-lite threshold and states | `predict_espritz.md` |
| `predict_disorder_domains` | `DisorderPredictor.PredictDisorderDomains` | metapredict domain decomposition of a per-residue score (or of the metapredict network score of a sequence) into IDRs and folded domains: Savitzky-Golay smoothing, threshold, gap closure, minimum IDR size, relaxed folded-gap re-evaluation | `predict_disorder_domains.md` |
| `predict_plddt` | `DisorderPredictor.PredictPlddt` | metapredict predicted AlphaFold2 pLDDT (V1 / V2 network, caller's files): 0-100, 0-1 fraction or rescaled disorder score | `predict_plddt.md` |
| `predict_foldindex` | `DisorderPredictor.PredictFoldIndex` | FoldIndex (Uversky charge-hydropathy) per-residue unfolded-region score, window 51; reproduces sherlocc.pl with sherloccRounding. | `predict_foldindex.md` |
| `predict_isunstruct` | `DisorderPredictor.PredictIsUnstruct` | IsUnstruct 2.02 Ising-model probability that each residue is unstructured (pattern option all / hisTagOnly / none). | `predict_isunstruct.md` |
| `predict_dynamine` | `DisorderPredictor.PredictDynaMine` | DynaMine backbone / side-chain S2 order parameters and PPII, coil, sheet, helix propensities (b2bTools 3.0.9 additive window models; type all / one). | `predict_dynamine.md` |
| `predict_ronn` | `DisorderPredictor.PredictRonn` | RONN per-residue probability of disorder (ten bio-basis-function networks, BioJava JRONN numerics), call and regions; prior 0.53. | `predict_ronn.md` |
| `predict_metapredict_all` | `DisorderPredictor.PredictMetapredictAll` | metapredict predict_all: disorder V1-V3 and pLDDT V1-V2 of one sequence from the caller's metapredict install (SEQERON_METAPREDICT_DATA). | `predict_metapredict_all.md` |
| `percent_disorder` | `DisorderPredictor.PercentDisorder` | metapredict percent_disorder: percentage of disordered residues by threshold or by the IDRs of the domain decomposition. | `percent_disorder.md` |
| `predict_disorder_metapredict_fasta` | `DisorderPredictor.PredictMetapredictFasta` | metapredict predict_disorder_fasta: per-residue disorder of every FASTA record (protfasta invalid-sequence handling). | `predict_disorder_metapredict_fasta.md` |
| `predict_plddt_fasta` | `DisorderPredictor.PredictPlddtFasta` | metapredict predict_pLDDT_fasta: per-residue predicted pLDDT of every FASTA record (protfasta invalid-sequence handling). | `predict_plddt_fasta.md` |
| `disorder_propensity` | `DisorderPredictor.GetDisorderPropensity` | TOP-IDP normalized propensity of a single amino-acid letter. | `disorder_propensity.md` |
| `is_disorder_promoting` | `DisorderPredictor.IsDisorderPromoting` | Whether a single amino-acid letter is disorder-promoting. | `is_disorder_promoting.md` |
| `predict_low_complexity_seg` | `DisorderPredictor.PredictLowComplexityRegions` | Protein SEG low-complexity (trigger/extension entropy thresholds) — from the disorder engine. | `predict_low_complexity_seg.md` |

## Motif / domain / topology — `ProteinMotifFinder.*`

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `predict_signal_peptide` | `ProteinMotifFinder.PredictSignalPeptide` | N-terminal signal peptide + cleavage site (`prokaryote` matrix flag; `searchLength=40` to decide presence). | `predict_signal_peptide.md` |
| `find_signal_peptide_cleavage_sites` | `ProteinMotifFinder.FindSignalPeptideCleavageSites` | All cleavage sites with score ≥ `minWeight`, best first (sigcleave report). | `find_signal_peptide_cleavage_sites.md` |
| `predict_transmembrane_helices` | `ProteinMotifFinder.PredictTransmembraneHelices` | TM helices (`windowSize`, hydropathy `threshold`); membrane topology with `method="toppred"` (`certainCutoff`, `putativeCutoff`, `coreWindow`, `wedgeWindow`, `minSegmentSpacing`, `criticalLoopLength`, `scale`, `maxTopologies`). | `predict_transmembrane_helices.md` |
| `predict_coiled_coils` | `ProteinMotifFinder.PredictCoiledCoils` | COILS coiled-coil regions + probability (`windowSize` 14/21/28, `threshold`, `matrix`, `weightCorePositions`, `scoreAllRegisters`). | `predict_coiled_coils.md` |
| `coiled_coil_profile` | `ProteinMotifFinder.PredictCoiledCoilProfile` | COILS score, probability and heptad position (`a`-`g`) of every residue. | `coiled_coil_profile.md` |
| `find_protein_domains_hmm` | `ProteinMotifFinder.FindDomainHitsByHmm` | SH3, PDZ and WD40 domains by bundled Pfam HMMs (GA cutoffs, or `minBitScore`); envelope, bit score, E-value (`databaseSize`). | `find_protein_domains_hmm.md` |
| `hmmalign` | `Plan7ProfileHmm.AlignSequence` | Whole-sequence alignment of each sequence to one HMMER3 profile (as `hmmalign`): 1-based coordinates, state path, PP codes, match columns; no score |
| `hmmsearch` | `Plan7ProfileHmm.HmmSearch` | Any HMMER3 profile text against many sequences, with the options of `hmmsearch` (`cutoff="ga"` for Pfam). 1-based coordinates. | `hmmsearch.md` |
| `find_protein_domains` | `ProteinMotifFinder.FindDomains` | Domains with an exact PROSITE pattern: C2H2 zinc finger, WD signature, kinase ATP site, P-loop. | `find_protein_domains.md` |
| `find_protein_motifs` | `ProteinMotifFinder.FindCommonMotifs` | Common protein sequence motifs. | `find_protein_motifs.md` |
| `scan_prosite_database` | `ProteinMotifFinder.FindPrositeEntryMatches` | All patterns and profiles of a local `prosite.dat` (`databasePath`; `skipFrequent=true` leaves out unspecific motifs; `accessions` selects entries; `scanProfiles=false` leaves out the profiles). | `scan_prosite_database.md` |
| `scan_prosite_profile` | `ProteinMotifFinder.ReadPrositeProfile` | One caller-supplied generalized profile: `pfsearch` / `pfscan` matches, no post-processing |
| `find_motif_by_prosite` | `ProteinMotifFinder.FindMotifByProsite` | Scan a PROSITE pattern in a protein (`prositePattern`, `motifName`). | `find_motif_by_prosite.md` |
| `prosite_to_regex` | `ProteinMotifFinder.ConvertPrositeToRegex` | Compile a PROSITE pattern to a regex (inspect before scanning); `matchAmbiguityCodes=true` gives the regex the scan uses. | `prosite_to_regex.md` |
| `prosite_expected_matches` | `ProteinMotifFinder.ExpectedRandomMatches` | Expected random matches of a pattern in `residueCount` residues (default 50 M, as ScanProsite). | `prosite_expected_matches.md` |
| `find_protein_low_complexity_regions` | `ProteinMotifFinder.FindLowComplexityRegions` | Protein SEG low-complexity — from the motif engine (`triggerComplexity`/`extensionComplexity` bits). | `find_protein_low_complexity_regions.md` |

## Composition — `SequenceStatistics`

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `hydrophobicity_profile` | `SequenceStatistics.CalculateHydrophobicityProfile` | Kyte–Doolittle sliding-window hydrophobicity (`windowSize`). Peaks corroborate TM; troughs corroborate IDRs. | `hydrophobicity_profile.md` |
