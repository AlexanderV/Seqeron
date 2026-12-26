# Seqeron.Genomics — Current Limitations

**Library:** Seqeron.Genomics (mission-critical)   **Last reviewed:** 2026-06-26 (CHROM-CENT-001: 2026-12-23; Metagenomics `META-*`: 2026-12-25)

This file lists **only what the library currently does NOT do** — genuine open limitations. Anything already
implemented (including opt-in alternatives, convention-parity modes, and resolved defects) is deliberately
**excluded**; those are recorded in the per-unit reports under `docs/Validation/reports/{UNIT}.md`, not here.

Every limitation below is `BY-DESIGN` and the unit is `✅ CLEAN` for its stated contract — these are honest scope
boundaries, never defects. They fall into three kinds:

- **Irreducible** — no algorithm or model can close it (physics / information theory).
- **Data-blocked** — needs a trained model / matrix / database that is gated, non-redistributable, or has never been measured / published.
- **Scope** — a deliberate out-of-scope boundary; use the named reference tool, or supply the input yourself.

## Runtime enforcement (`LimitationPolicy`)

`Seqeron.Genomics.Core.LimitationPolicy` has **three modes**, least → most permissive — `Strict` <
`Moderate` < `Permissive`. A guarded call throws `SeqeronLimitationException` (naming the limitation,
what it is related to, and how to obtain the result another way) when the effective mode is *more
restrictive* than that limitation's **minimum access mode**. The default is **`Moderate`**. Set
`LimitationPolicy.DefaultMode`, or scope a region with `using (LimitationPolicy.Use(mode)) { … }`.

- **`Strict`** — only the ideal **and complete** result: throws on every guarded branch below.
- **`Moderate`** (default) — throws on the **non-ideal-output** branches; **allows** the
  **correct-but-incomplete / narrower-contract** branches.
- **`Permissive`** — allows everything (historical best-effort).

**Minimum access mode per guarded unit** (single source of truth: `LimitationCatalog`):

| Min mode | Units (guarded branch) |
|----------|------------------------|
| **`Permissive`** (non-ideal output — blocked in Strict & Moderate) | PARSE-FASTQ-001 (encoding undetermined), CHROM-CENT-001 (`Sf1OrSf2Dimeric`, only with a caller reference that has no families), DISORDER-REGION-001 (uncalibrated confidence — use `PredictDisorderRegions` for the validated boundaries), MIRNA-TARGET-001 (partial context++) |
| **`Moderate`** (correct-but-incomplete — blocked only in Strict) | ONCO-MHC-001 (SMM/BIMAS matrix score), ONCO-IMMUNE-001 (ABIS/caller-matrix deconvolution & ESTIMATE purity), META-BIN-001 (domain-level CheckM), PROBE-DESIGN-001 (qualitative MGB rules) |

Rows below with **no runtime guard** (documented only): the irreducible **RNA-STRUCT-001** pair (the
result is exact for the stated NN-energy model / csr-PK grammar, and the shortfall is undetectable per
call) and **MIRNA-PRECURSOR-001** (read-stacking is not implemented — nothing is returned to gate), and the
sequence-only centromere prediction of **CHROM-CENT-001** (the shortfall is undetectable per call).

---

## 1. Irreducible (cannot be closed by any implementation)

| Unit | Not done | Why irreducible |
|------|----------|-----------------|
| PARSE-FASTQ-001 | Auto-disambiguation of Phred+33 vs Phred+64 for a FASTQ in which **every** read is confined to the overlap range (ASCII 64–74). | Such input is genuinely ambiguous (information-theoretic): both encodings decode it without error. `DetectEncoding(IEnumerable<string>)` resolves the normal case from the rest of the file (a single character &lt; 64 proves Phred+33; a character &gt; 74 with none below 64 infers Phred+64) and flags only the wholly overlap-confined file `Ambiguous`, defaulting to Phred+33 — that residual case cannot be resolved by any method. |
| RNA-STRUCT-001 | Recovering tertiary-stabilised knots (e.g. BWYV / PDB 437D) as the MFE structure. | Not representable by *any* nearest-neighbour thermodynamic model — an energy-model floor, not an algorithm gap. |
| RNA-STRUCT-001 | Detecting pseudoknot classes outside the csr-PK grammar (kissing hairpins / loop–loop, triple-crossing / chained, helices with more than one bulge or with bulges larger than 1 nt; one 1-nt bulge per helix is supported, "relaxed csr-PK"). | The loop–loop interaction energy has never been experimentally measured (Sperschneider 2011 → heuristic estimate only); a faithful detector would need an unsourced energy constant. |
| META-BIN-001 | Label-for-label agreement with CONCOCT / MaxBin 2 where the reference's own result is not determined: `concoct` with 100 % of the PCA variance and a zero-variance component, or exact ties among a handful of contigs; MaxBin 2 choices that follow Perl hash order (taken in input order here). | The reference's labels change with rounding noise (1e-14 perturbations) or with Perl's randomised hash order, so there is no single result to reproduce. |

## 2. Data-blocked (needs a trained model / matrix / database that is gated, non-redistributable, or never measured)

| Unit | Not done | Blocking data |
|------|----------|---------------|
| ONCO-MHC-001 | (1) NetMHCpan-style trained models (the proprietary NetMHCpan-4.1 ANN). (2) The MHCflurry presentation / antigen-processing models — **not implemented yet** (MHCflurry is Apache-2.0 with open weights; only its affinity network is ported). (3) BIMAS **10-mer** tables and BIMAS alleles outside the 41 bundled tables (33 alleles, 8-/9-mers, `LoadBundledBimasMatrix`). (4) The IEDB SMM / SMMPMBEC matrices are not embedded. | (1) NetMHCpan-4.1 is the vendor's trained model — use that tool. (3) BLOCKED: BIMAS 10-mer tables could not be obtained (sources tried: the NIH BIMAS server answers 502, `web.archive.org` is refused, Parker 1994 full text is behind a 403, epytope carries only 8-/9-mers). (4) The IEDB package is under the Non-Profit Open Software License 3.0 (copyleft on distributed copies and conversions); embedding is an owner decision. A user's own copy loads through `LoadIedbSmmMatrix` after `tools/review/oracles/B26/iedb_smm_dump.py`. |
| ONCO-IMMUNE-001 | The **CIBERSORT-LM22-identical** signature matrix (exact-CIBERSORT parity). | LM22 is distributed by Stanford under a **no-redistribution** licence, gated behind registration; only the exact matrix is blocked. The ESTIMATE absolute-purity cosine (`EstimateTumorPurity`, and the `TumorPurity` field of `EstimateInfiltration`, which is the same cosine; NaN where it is negative) was fitted on Affymetrix / ABSOLUTE data only (Yoshihara 2013; the reference packages compute it only for Affymetrix) — use `EstimateInfiltration(profile, isAffymetrix: false)` for other platforms (no purity). ESTIMATE scores are on the package's scale only over its 10,412-gene common list (GPL data of the ESTIMATE package, not bundled; pass it through the `commonGenes` overload); nothing is normalised across a cohort. |
| META-BIN-001 | The **per-lineage-specific** CheckM marker refinement + the **reference genome tree** for lineage placement. | The gated `checkm_data` (large trained DB) and the TIGRFAM-defined markers (CC BY-SA 4.0, not redistributable here) are caller-supplied; only domain-level completeness/contamination ships. CheckM marker-set files are read by `ParseCheckMMarkerSets`. |
| META-BIN-001 | MaxBin 2's own gene calling and bundled marker profiles (`BinContigsMaxBin` / `bin_contigs` `algorithm=maxbin2`). | FragGeneScan is GPL (README of FragGeneScan 1.32) and is not ported; MaxBin's `marker.hmm` is not bundled. Pass the `hmmsearch --domtblout` hits of MaxBin's two stages (`ParseHmmsearchDomtblout`), or proteins of another gene caller with the profiles (`FindMaxBinMarkerHits`), whose seeds can differ. |
| META-RESIST-001 | Prodigal's gene calls in RGI's metagenomic contig mode (`FindResistanceGenesInContigs` for contigs under 20 kb or low quality) with default models. | Prodigal's 50 pre-trained models are GPL-3.0; the library uses its own. Pass Prodigal's in `RgiContigOptions.MetagenomicModels` to reproduce its calls. |
| CHROM-CENT-001 | The oldest suprachromosomal family, SF18 (monomer classes Pa, Ta), has no reference monomer and gets the closest older family or none; short pieces (a few monomers) of archaic SF01/SF02 arrays can come out as SF5, whose classes they contain. SF1 vs SF2 is resolved by the bundled reference; it stays open only when the caller passes monomers without a family (e.g. the Dfam set). | The published CC BY alignment (figshare 19299857) covers SF4–SF17 only; Pa and Ta exist only in HMM files without a licence, and the CC0 T2T annotation has no SF18 label. Callers holding such monomers pass them, with `Family`, to `AssignSuprachromosomalFamily`. |
| VARIANT-ANNOT-001 | **PolyPhen-2** and **CADD** scores are not computed (`PolyphenScore` / `CaddScore` stay null; no substitute score is invented). **SIFT** is computed (`BuildSiftProfile`, `PredictSift`, `WithSiftScore`, MCP `predict_sift`, SIFT 4G algorithm) **only from a homolog alignment the caller supplies**; the homolog search that produces that alignment (database search, E-value filtering, SIFT's own alignment building) and precomputed SIFT databases are not available, and `SiftScore` of an annotation stays null until `WithSiftScore` is applied. | PolyPhen-2 is a trained classifier over separately licensed model and feature databases; CADD is a trained model over a multi-GB annotation set. The SIFT homolog search needs a protein database. Run those tools (or any aligner / search) for the missing inputs and scores. |
| DISORDER-REGION-001 | A calibrated per-residue / per-region disorder **confidence** value. | No disorder predictor publishes a calibrated confidence standard (the region boundaries themselves follow the validated TOP-IDP threshold). |

## 3. Scope boundaries (deliberate — use the named reference tool, or supply the input)

| Unit | Not done | Use instead |
|------|----------|-------------|
| PROBE-DESIGN-001 | The quantitative **MGB (minor-groove binder) ΔTm**, and dual-quencher labelling. | The MGB ΔTm model (Kutyavin 2000 / MGB-Eclipse) is empirical/proprietary with no published closed form — use a chemistry-specific tool; dual-quencher has no Tm impact. |
| MIRNA-TARGET-001 | A full context++ score from a single miRNA + 3'UTR: `PCT` needs multi-species alignment evidence (species carrying the site; the TargetScan trees and sigmoid parameters are bundled) and `Len_ORF` / `ORF8m` need the transcript's ORF sequence. `TA_3UTR` / `SPS` (bundled TargetScan table) and `SA` (RNAplfold -W 80 -L 40) are computed by default. | Supply `OrfSequence` and a `PctConservation` (species with the site, or `ScoreTargetScanConservation` from an alignment); `ComputeTa3Utr` is available for a custom 3'UTR set. |
| CHROM-CENT-001 | `AnalyzeCentromere` / `FindCentromereCandidates` predict from the sequence only: neocentromeres and centromeres without a tandem repeat are not found, and monomers outside 100–200 bp need explicit period limits. | The position of a functional centromere is set by CENP-A chromatin: use CENP-A ChIP-seq or CUT&RUN data. For other monomer lengths set `MinPeriod` / `MaxPeriod` of `FindCentromereCandidates`. |
| MIRNA-PRECURSOR-001 | The **read-stacking** (small-RNA-seq pileup) read-support score of miRDeep2. | Only the *qualitative* model is published (Friedländer 2008/2012); the closed-form log-odds exists only in a gated 2008 supplement and the GPL miRDeep2 source, so it is not re-implementable from retrievable sources. Use miRDeep2 with the caller's reads for the read-support signal. |
| META-CLASS-001 | A Kraken database builder for real libraries and Kraken 2's other modes: the database is built from caller references (no download); minimizers are stored exactly (no compact-hash collisions); library low-complexity masking and `build_db`'s thread-dependent splitting of long references are not done; `--quick` and translated (protein) search are not provided. With `confidenceThreshold`, ambiguous k-mers are not counted in Q (the manual's definition; the `kraken2` binary counts them). | Mask the library first (`k2mask` / `dustmasker`), or run Kraken 2. |
| META-ALPHA-001 | Unseen-richness correction (Chao1) for non-integer abundances: singletons and doubletons are undefined, `Chao1Estimate` = observed richness. | Supply raw integer read counts. |
| META-FUNC-001 | Profile-HMM or orthology-group annotation and more than one reported hit per query; COG category only as given by the database entry. `PredictFunctions` (motif mode) is exact containment with ungapped statistics. | Use `PredictFunctionsByAlignment` (`blastp` search, caller-supplied reference proteins) for homology; eggNOG-mapper / InterProScan for orthology and domain annotation. |
| META-PATHWAY-001 | Bundled pathway definitions and gene lengths. `FindPathwayEnrichment` is unweighted hypergeometric ORA with no size filter unless requested. | Supply pathway membership (and lengths to `FindPathwayEnrichmentLengthBiased` for GOseq length-bias correction); set `MinPathwaySize` / `MaxPathwaySize`. |
| META-TAXA-001 | ALDEx2 `aldex.glm` / `aldex.kw` (more than two conditions, covariates); digit-for-digit ALDEx2 values (`AnalyzeDifferentialAbundanceAldex2` has its own Monte-Carlo generator: reproducible per seed, statistically equal). | Run ALDEx2 in R. |
| META-BIN-001 | `AssignBinTaxonomy` is BAT's voting rule over Kraken contig classifications, not BAT's ORF / DIAMOND pipeline. MaxBin's read-based abundance estimation, `-reassembly` and `-plotmarker` are not part of the methods. MaxBin's 80-bit floating-point ties are not emulated. | Supply a k-mer database (`BuildKmerDatabase`) for taxonomy, or use CAT/BAT / GTDB-Tk; run the reference scripts for the preprocessing steps. |
| META-RESIST-001 | Databases and cut-offs are not bundled. Not provided: ResFinder's HTML output (the JSON, table and text files are; database versions / commits in the JSON are caller text or `unknown`); KMA modes other than the command lines of ResFinder and `rgi bwt` (`KmaMapReadsToSam`); of `rgi bwt` the Bowtie2 aligner (GPL-3.0+; its SAM is accepted by `RgiBwtReport`); `-a bwa` (`BwaMapReadsToSam`) can differ from bwa where chains of seeds share reference positions (tandem repeats; XS, XA / SA, ties) until `BwaMem.cs` takes `tools/review/oracles/B17/bwamem_kbtree.patch`; `card_annotation` / `wildcard_annotation` and `heatmap`; DIAMOND and pyrodigal options, protein knock-out / efflux meta-models. | Supply ResFinder / PointFinder / CARD / AMRFinderPlus database files (`AmrOrganismData` includes `stx.prot`); use the reference tool for the omitted modes. |

---

## How to read this

- This file lists capability/scope limitations only; pure **performance** optimisations (e.g. a genome-scale seeded index where an exhaustive scan already returns the same result) are not limitations and are not listed.
- For **research / pipeline** use, every row is a normal scope boundary of a from-first-principles library — the algorithm is validated correct for its stated contract.
- For **clinical / decision-grade** use, the §2 oncology rows mark layers that require an external validated predictor and clinical sign-off — the library computes the rule, not the trained model behind it.
- **Irreducible** rows can never be closed; **data-blocked** rows reopen only when the gated / unmeasured data becomes available (several already accept it via a caller-supplied loader); **scope** rows point to the reference tool, or accept the input from the caller.
- Each row traces to its per-unit validation report under `docs/Validation/reports/` (all `✅ CLEAN`). A unit that re-validated `PASS-WITH-NOTES` (🟡) but is **not** listed here carries only a by-design convention or an already-resolved doc/code note — recorded in its report, not a capability gap.
- The `META-*` rows other than the CheckM data row trace to `docs/Validation/review-2026-09/B17.md`.
