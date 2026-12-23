# MHC-Peptide Binding Classification

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology / Neoantigen prediction |
| Test Unit ID | ONCO-MHC-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Framework |
| Last Reviewed | 2026-12-23 (B26 review: SMM transform corrected to IEDB `10^score`; audit round 1: BIMAS 8-/9-mer tables bundled, IEDB SMM user workflow) |

## 1. Overview

This unit (a) classifies a peptide–MHC pair into binding-strength categories (Strong / Weak / NonBinder) from a predicted binding affinity (IC50 in nM) or %Rank and validates the peptide length, and (b) provides an **opt-in matrix-based predictor** that turns a position-specific scoring matrix into a predicted affinity: the BIMAS / Parker (1994) product rule (predicted half-time of dissociation) [6][7] and the SMM / Peters & Sette (2005) + IEDB transform `IC50 = 10^score` (score = offset + Σ contributions = log10 IC50 nM) [8][9], which chains into the same classifier. The threshold model is specification-driven with no learned parameters [1][2][3]. The **BIMAS coefficient tables for 33 HLA class I alleles (41 tables: 9-mers for all, 8-mers for 8 of them) are bundled** and reachable through `LoadBundledBimasMatrix` / `GetBundledBimasAlleles` (values from epytope 4.0.1, BSD-3-Clause; Parker 1994 coefficients) [6][12][13]; any other matrix (BIMAS 10-mers or other alleles, an SMM / SMMPMBEC matrix) is supplied by the caller through `LoadScoringMatrix` / `LoadIedbSmmMatrix`. The IEDB SMM / SMMPMBEC matrices are **not embedded**: the IEDB package is under the Non-Profit Open Software License 3.0, whose §1(c) requires every distributed copy of the work or a derivative to be licensed under the same licence (or OSL 3.0 under §17(d)); whether to accept that for this MIT-licensed library is an owner decision [14]. A user can load a matrix from their own copy of the IEDB package with the tool in §5.1. The pan-allele NetMHCpan neural model is not implemented [1]; the MHCflurry presentation / antigen-processing models are **not implemented yet** (MHCflurry is Apache-2.0 with open weights; only its affinity network is ported) (hence Implementation Status **Framework**).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Neoantigen prediction (ONCO-NEO-001) enumerates candidate mutant 8–14-mer peptides. Whether such a peptide is presented depends on its binding affinity to a patient HLA allele. Affinity is predicted as an IC50 (half-maximal inhibitory concentration, lower = stronger) or as a %Rank (percentile of the score against random natural peptides, lower = stronger) [1]. Downstream selection then thresholds these predicted values into binder categories using community-standard cutoffs [1][2][4].

### 2.2 Core Model

Given a predicted value `v` and per-class strong/weak cutoffs `(s, w)` with `s < w`, the category is:

- Strong  iff `v < s`
- Weak    iff `s ≤ v < w`
- NonBinder iff `v ≥ w`

Cutoffs (all strict `<`):

- IC50 (nM): `s = 50`, `w = 500` — Sette et al. 1994 "≈500 nM (preferably 50 nM or less)" [2]; IEDB "<50 nM high affinity, <500 nM intermediate affinity" [4]; 500 nM binder demarcation corroborated by Roomp et al. 2010 [3].
- %Rank class I: `s = 0.5`, `w = 2` — Reynisson et al. 2020 "by default, %Rank < 0.5% and %Rank < 2% ... for SBs and WBs for class I" [1].
- %Rank class II: `s = 2`, `w = 10` — Reynisson et al. 2020 "%Rank < 2% and %Rank < 10%, for SBs and WBs for class II" [1].

Peptide-length validity (inclusive bounds):

- Class I: 8–14 — Reynisson et al. 2020 ("8 to 14 amino acids"); the NetMHCpan-4.1 class I service offers 8/9/10/11/12/13/14-mer peptide options [1]. (Earlier this unit adopted the narrower 8–11 default; the accepted range is now the full NetMHCpan-4.1 class I window 8–14, shared with the ONCO-NEO-001 windowing constants.)
- Class II: 13–25 — IEDB MHC class II tool description ("typically range between 13 and 25 amino acids long") [5]. This is a *typical* range, not a predictor limit (NetMHCIIpan-4.0 states it "can predict for peptides of any length"), so the class II length gate is a presentability policy of this library.

**Matrix-based prediction (opt-in).** A position-specific scoring matrix has one residue→value row per peptide position plus a scalar final constant. Two published scoring conventions are supported:

- **BIMAS / Parker (1994)** — the predicted half-time of dissociation is the **product** of the position-specific coefficients times a final constant: `T½ = FinalConstant · ∏_i coeff[i][peptide[i]]`. The running score starts at 1.0; an unlisted/ambiguous residue contributes the neutral coefficient 1.0 (no effect). Higher T½ = stronger binder. Source: BIMAS scoring documentation ("The initial (running) score is set to 1.0 … multiplied by the coefficient … multiplied by a final constant to yield an estimate of the half time of disassociation") [7]; Parker 1994 ("calculated by multiplying together the corresponding coefficients") [6].
- **SMM / Peters & Sette (2005), IEDB** — the score is the **sum** of position-specific additive contributions plus an intercept (offset) and is the **base-10 logarithm of the IC50 in nM** ("log(IC50) values should be used" as the fitted target [8]); the IC50 is `IC50 = 10^score` (IEDB `mhc_i` `SMMMatrix.predict_peptide_list`: `score = offset + Σ mat[aa][pos]`, `ic50 = math.pow(10, score)`, unit "IC50 (nM)") [9]. Lower IC50 = stronger binder (a favourable residue has a *negative* contribution). An unlisted residue contributes 0 (additive identity). The `50000^(1−x)` "log50k" transform (`log50k = 1 − log(IC50)/log(50000)`) belongs to the neural predictors (NetMHC, MHCflurry `to_ic50`), **not** to SMM matrices — applying it to an SMM score gives absurd IC50s (the real IEDB HLA-A\*02:01 9-mer matrix scores SLYNTVATL 1.70711 → 10^1.70711 = 50.95 nM, as the IEDB web API reports; 50000^(1−1.70711) would be 4.8e-4 nM).

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | IC50 input must be a finite value > 0 | IC50 is a positive concentration; Registry invariant "IC50 > 0"; the method throws otherwise |
| INV-02 | %Rank input must be in [0, 100] | %Rank is a percentile of scores from random peptides [1]; the method throws otherwise |
| INV-03 | Categories are monotone in the score: a smaller IC50/%Rank yields an equal-or-stronger category | `s < w` and nested strict thresholds |
| INV-04 | Cutoffs are strict `<`; a value exactly at a cutoff falls in the weaker category | Verbatim "<" in [1] and IEDB tiers [4] |
| INV-05 | SMM `IC50 = 10^score` is strictly increasing in score (score = log10 IC50 nM); score 0→1, 1→10, 2→100, 3→1000 nM; always > 0 (finite unless the score overflows 10^308) | IEDB `mhc_i` SMM [9]; Peters & Sette 2005 [8] |
| INV-06 | BIMAS `T½ = FinalConstant · ∏ coefficients`; an unlisted residue contributes the neutral coefficient 1.0 | BIMAS scoring docs [7]; Parker 1994 [6] |
| INV-07 | `Predict*` require a non-empty matrix and `peptide.Length == matrix.Rows.Count`; else `ArgumentException` (null peptide → `ArgumentNullException`) | Implementation contract (one row per position) |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `ic50Nm` | `double` | required | Predicted IC50 in nanomolar | finite, > 0 |
| `percentRank` | `double` | required | Predicted %Rank percentile | [0, 100] |
| `mhcClass` | `MhcClass` | required | ClassI or ClassII | enum |
| `peptideLength` | `int` | required | Peptide residue count | any int (out-of-range ⇒ invalid) |
| `peptide` | `string` | required | Peptide for matrix scoring | length must equal `matrix.Rows.Count` |
| `matrix` | `PmhcScoringMatrix` | required | Scoring matrix (per-position residue→value rows + final constant): bundled BIMAS table or caller-supplied | ≥ 1 row |
| `allele` | `string` | required | (`LoadBundledBimasMatrix`) HLA allele label | one of the 33 bundled alleles; spellings `HLA-A*02:01`, `A*02:01`, `HLA-A0201`, `A_0201`, lower case, `:01:01` suffixes, `Cw` for `C` are accepted; `HLA-B*40` (group table) is distinct from `HLA-B*40:01` |
| `peptideLength` | `int` | required | (`LoadBundledBimasMatrix`) peptide length of the table | 8 or 9, and a table must exist for that allele |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| return | `BindingStrength` | Strong / Weak / NonBinder |
| return | `bool` | (`IsValidPeptideLength`) whether length is in the class range |
| return | `double` | (`PredictBindingHalfLifeBimas`) predicted half-time of dissociation (BIMAS units); (`PredictIc50Smm`) predicted IC50 (nM) |
| return | `(double Ic50Nm, BindingStrength Strength)` | (`PredictAndClassifySmm`) predicted IC50 + its category |
| return | `PmhcScoringMatrix` | (`LoadScoringMatrix`, `LoadIedbSmmMatrix`) parsed caller-supplied matrix; (`LoadBundledBimasMatrix`) the immutable shared bundled BIMAS table (`PmhcScoringMethod.BimasHalfLife`) |
| return | `IReadOnlyList<BundledBimasAllele>` | (`GetBundledBimasAlleles`) the 33 allele labels (ordinal order) with the available lengths |

### 3.3 Preconditions and Validation

`ClassifyBindingAffinity` throws `ArgumentOutOfRangeException` for NaN, ∞, or `ic50Nm ≤ 0`. `ClassifyBindingRank` throws `ArgumentOutOfRangeException` for NaN or `percentRank ∉ [0,100]`. `IsValidPeptideLength` is total (returns `false` for any out-of-range or non-positive length). `ClassifyMhcBinding` returns `NonBinder` for an invalid length before evaluating affinity (so an invalid-length peptide is never reported as a binder), and otherwise propagates `ClassifyBindingAffinity` validation. The matrix predictors throw `ArgumentNullException` for a null peptide and `ArgumentException` when the matrix has no rows or the peptide length differs from the row count (INV-07); `LoadScoringMatrix` throws `ArgumentNullException` for null input, `ArgumentOutOfRangeException` for an undefined `PmhcScoringMethod`, and `FormatException` for a malformed token (including the bare `CONST VALUE` form — only `CONST=VALUE` is accepted), a non-numeric value, or a multi-character residue key. `LoadBundledBimasMatrix` throws `ArgumentException` (parameter `peptideLength`) for a length other than 8 or 9, `ArgumentException` (parameter `allele`) for an unrecognisable allele or one with no bundled table (the message lists every bundled allele with its lengths), `ArgumentException` (parameter `peptideLength`) for a bundled allele without a table of that length, and `ArgumentNullException` for a null allele; there is never a fallback to another allele. `LoadIedbSmmMatrix` throws `ArgumentNullException` for null input and `FormatException` unless the text is exactly `NumCols: L` + 20 distinct standard-residue rows of L finite numbers + one intercept line (a bare number or `Intercept <number>`). A score so extreme that `10^score` overflows to ∞ (or underflows to 0) gives an IC50 that `ClassifyBindingAffinity`/`PredictAndClassifySmm` reject with `ArgumentOutOfRangeException`.

## 4. Algorithm

### 4.1 High-Level Steps

1. (Optional, `ClassifyMhcBinding`) Reject peptides whose length is outside the MHC class range → NonBinder.
2. Validate the supplied value (IC50 > 0, or %Rank ∈ [0,100]).
3. Compare against the strong cutoff, then the weak cutoff, using strict `<`.
4. Return Strong / Weak / NonBinder.

### 4.2 Decision Rules, Scoring, Reference Tables

| Class | Metric | Strong (`<`) | Weak (`<`) | Source |
|-------|--------|-------------|-----------|--------|
| I/II | IC50 (nM) | 50 | 500 | [2][4][3] |
| I | %Rank | 0.5 | 2 | [1] |
| II | %Rank | 2 | 10 | [1] |
| I | length | — | — | 8–14 inclusive [1] |
| II | length | — | — | 13–25 inclusive [5] |

Matrix-based prediction (opt-in):

| Convention | Combine rule | Predicted quantity | Source |
|------------|--------------|--------------------|--------|
| BIMAS | `T½ = FinalConstant · ∏ coeff` (missing residue = 1.0) | half-time of dissociation (higher = stronger) | [6][7] |
| SMM | `score = intercept + Σ contrib` (missing residue = 0); `IC50 = 10^score` | IC50 nM (lower = stronger) → `ClassifyBindingAffinity` | [8][9] |

Bundled BIMAS tables: 41 tables (33 nine-mer + 8 eight-mer) = 7,220 coefficients + 41 final constants; every value is exactly a decimal with at most two significant digits (coefficients 0.003 … 200; the seven distinct constants are 0.002, 0.01, 0.05, 0.069, 0.1, 0.2, 1). HLA-A\*02:01 9-mer anchors: position 2 L 72, M 52, I 9.9, V 6.3, Q 7.3; position 9 V 14, L 4.3, I 2.1, T 1.5; constant 0.069. The tables are hashed in a test (SHA-256 of the canonical dump `b0fd5f28e28955071ed985e4f4da2fb666b57420fd8dbe40dfe67cf6b96c4359`, 147,719 bytes).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| each classification / validation | O(1) | O(1) | two comparisons |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Neoantigen.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs)

- `OncologyAnalyzer.ClassifyBindingAffinity(double)`: IC50 (nM) → BindingStrength.
- `OncologyAnalyzer.ClassifyBindingRank(double, MhcClass)`: %Rank → BindingStrength (per-class cutoffs).
- `OncologyAnalyzer.IsValidPeptideLength(int, MhcClass)`: length range check.
- `OncologyAnalyzer.ClassifyMhcBinding(int, double, MhcClass)`: length gate + affinity classification.
- `OncologyAnalyzer.PredictBindingHalfLifeBimas(string, PmhcScoringMatrix)`: BIMAS product rule → half-time of dissociation.
- `OncologyAnalyzer.PredictIc50Smm(string, PmhcScoringMatrix)`: SMM sum + offset, `IC50 = 10^score` → IC50 (nM).
- `OncologyAnalyzer.PredictAndClassifySmm(string, PmhcScoringMatrix)`: `PredictIc50Smm` → `ClassifyBindingAffinity` (predict→classify chain).
- `OncologyAnalyzer.LoadScoringMatrix(IEnumerable<string>[, PmhcScoringMethod])`: parse a caller-supplied matrix (`CONST=…` + `RESIDUE=VALUE` rows; only the `=` form of `CONST` is accepted). Without a `CONST` the constant defaults to the convention's identity: 1.0 (BIMAS product, the one-argument overload) or 0.0 (SMM sum, `PmhcScoringMethod.SmmIc50`).
- `OncologyAnalyzer.LoadIedbSmmMatrix(IEnumerable<string>)`: parse an IEDB SMM matrix text file (`NumCols: L`, 20 residue rows of L values, offset) exactly as IEDB's `SMMMatrix.load_text_file` reads it, with strict validation.
- `OncologyAnalyzer.LoadBundledBimasMatrix(string allele, int peptideLength)`: the bundled BIMAS coefficient table of an allele as a `PmhcScoringMatrix` (convention `BimasHalfLife`; 8- and 9-mers; thread-safe lazy loading of the embedded resource `Resources/bimas_hla_class1.tsv`, 150,173 bytes; provenance in `Resources/BIMAS_NOTICE.txt`). Use it with `PredictBindingHalfLifeBimas`: for A\*02:01 NLVPMVATV = 0.069 · 72 · 2.3 · 14 = 159.9696.
- `OncologyAnalyzer.GetBundledBimasAlleles()`: the allele labels (HLA-A 9, HLA-B 20, HLA-C 4) with the available lengths. Two labels are not IMGT-style four-digit alleles: `HLA-B*40` (a two-digit group table, different from `HLA-B*40:01`) and `HLA-B*04:01` (epytope's label of a table that is not an IMGT/HLA allele).
- `OncologyAnalyzer.PmhcScoringMatrix` / `PmhcScoringMethod`: the matrix record and scoring-convention enum.

**IEDB SMM / SMMPMBEC matrices (not embedded) — user workflow.** Download the IEDB MHC-I standalone package (https://downloads.iedb.org/tools/mhci/3.1.7/IEDB_MHC_I-3.1.7.tar.gz; licence NPOSL 3.0, the user's own copy), convert one matrix with `python3 -I tools/review/oracles/B26/iedb_smm_dump.py --package IEDB_MHC_I-3.1.7.tar.gz --method smm --allele HLA-A*02:01 --length 9 --out mats` (the tool reads the `.cpickle` with a restricted unpickler and writes `smm__HLA-A-0201-9.matrix.txt` in the layout `LoadIedbSmmMatrix` reads, plus an `.expected.tsv` with IC50s computed by IEDB's own formula), then `OncologyAnalyzer.LoadIedbSmmMatrix(File.ReadLines("mats/smm__HLA-A-0201-9.matrix.txt"))` and `PredictIc50Smm` / `PredictAndClassifySmm`; `--method smmpmbec` gives the SMMPMBEC matrices. An opt-in `[Explicit]` test (`OncologyAnalyzer_IedbSmmDump_Tests`, environment variable `SEQERON_IEDB_SMM_DIR` = the output directory) checks that the library reproduces IEDB's numbers for every dumped matrix (verified for all 268 SMM and 270 SMMPMBEC matrices of 3.1.7, and for HLA-A\*02:01 9-mer against the IEDB web API: SMM 50.95 / 2931.64 / 48.65 nM, SMMPMBEC 51.46 / 2880.25 / 45.75 nM for SLYNTVATL / SYFPEITHI / GILGFVFTL).

**MHCflurry pan-allele affinity predictor** — [MhcflurryAffinityPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryAffinityPredictor.cs) (a faithful port of MHCflurry's Class I pan-allele binding-affinity network [10][11]):

- `MhcflurryAffinityPredictor.EncodePeptide(string)`: BLOSUM62 `left_pad_centered_right_pad` peptide encoding (945 values; lengths 5–15; the lenient `allow_unsupported_amino_acids=True` encoder — unknown letters become the X vector).
- `MhcflurryAffinityPredictor.IsSupportedPeptide(string?)`: the predictor's input filter — length 5–15 and only the 20 standard residues (either case), exactly `Class1AffinityPredictor.predict`'s `^[ACDEFGHIKLMNPQRSTVWY]+$` rule.
- `MhcflurryAffinityPredictor.EncodePseudosequence(string)` / `GetPseudosequence(string)` / `GetAllelePseudosequences()`: the bundled 37-residue allele pseudosequence table (Apache-2.0; identical to the release's `allele_sequences.csv`, read-only). Lookup is by the canonical MHCflurry name; `normalize_allele_name` is the MHC-WEIGHTS-001 entry point's job.
- `MhcflurryAffinityPredictor.ToIc50(double)`: the `IC50 = 50000^(1−x)` regression-target transform.
- `MhcflurryAffinityPredictor.LoadWeightPack(Stream)`: load an ensemble of pan-allele networks from an MHCflurry weight pack (exact reads, layer-chain/shape validation before any data allocation, finite weights, trailing bytes ignored; every violation is an `InvalidDataException`).
- `MhcflurryAffinityPredictor.Network.ForwardRaw / PredictIc50`: the per-network feed-forward pass (feedforward + with-skip-connections topologies).
- `MhcflurryAffinityPredictor.PredictIc50(networks, peptide, allele)`: geometric-mean ensemble IC50 (`exp(mean(log ic50))`). Peptide must pass `IsSupportedPeptide` (length → `ArgumentOutOfRangeException`, non-standard residue → `ArgumentException`, as the reference predictor raises `ValueError`).
- `MhcflurryAffinityPredictor.PredictAndClassify(networks, peptide, allele)`: predict → `OncologyAnalyzer.ClassifyBindingAffinity` chain.
- `MhcflurryAffinityPredictor.LoadPercentRankTable(Stream)` / `PredictPercentRank(table, ic50, allele)` / `TryPredictPercentRank` / `PredictIc50AndPercentRank(networks, table, peptide, allele)`: MHCflurry's **affinity percent rank** (`prediction_percentile`) [10][11][15]. `percent_ranks.csv` of the model release (83 MB, 6 417 allele columns; **not embedded**, caller-supplied like the weights) holds, per allele, the CDF of the ensemble IC50 of random peptides over 1 000 log-spaced bin edges 1…50 000 nM; the rank of an IC50 is `cdf[numpy.searchsorted(edges, ic50)]` (left insertion), `min(., 100)`, NaN → NaN, computed once in `PercentRankTable` (MHC-WEIGHTS-001) which these entry points delegate to (bundled pseudosequence table as donor map: an allele without a column is ranked with the first allele, sorted, that has the identical pseudosequence — `HLA-A*24:02` → `HLA-A*24:01`; none → `KeyNotFoundException`, the reference's `ValueError`; `TryPredictPercentRank` is the `throw=False` form, NaN). The rank of the **ensemble** IC50 is returned, as in `predict_to_dataframe`. Smaller = stronger binder; lower values are not comparable with NetMHCpan's %Rank, so the `ClassifyBindingRank` cutoffs are applied by the caller by choice.

### 5.2 Current Behavior

The threshold half is a pure O(1) comparison; no search/matching, so the repository suffix tree is not applicable. The matrix predictor is a single linear pass over the peptide (product for BIMAS, sum for SMM). The BIMAS 8-/9-mer coefficient tables of 33 alleles are embedded (above); every other matrix is caller-supplied via `LoadScoringMatrix` / `LoadIedbSmmMatrix` (or constructed directly). The bundled tables are parsed once, strictly (a malformed resource throws `InvalidOperationException`), and shared as immutable matrices. All cutoffs and the SMM log base (`SmmLogBase = 10`) are named source-cited constants. Default behaviour is unchanged: the predictors are opt-in additions; existing callers of the classifiers see no change.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- IC50 cutoffs 50 nM (strong) / 500 nM (weak), strict `<` [2][4][3].
- %Rank cutoffs class I 0.5/2, class II 2/10, strict `<` [1].
- Length ranges class I 8–14, class II 13–25 [1][5].
- BIMAS product rule `T½ = FinalConstant · ∏ coeff`, neutral coefficient 1.0 [6][7].
- SMM transform `IC50 = 10^score`, score = intercept + Σ contributions (IEDB `mhc_i` reference; verified with the real IEDB HLA-A\*02:01 9-mer matrix: SLYNTVATL / SYFPEITHI / GILGFVFTL → 50.946 / 2931.64 / 48.653 nM = the IEDB web API's 50.95 / 2931.64 / 48.65) [8][9].
- MHCflurry Class I pan-allele binding-affinity network [10][11]: BLOSUM62 `left_pad_centered_right_pad` peptide encoding (945), the 37-residue allele pseudosequence (777, bundled), the feed-forward forward pass (`tanh` hidden / `sigmoid` output; both `feedforward` and `with-skip-connections` topologies), `to_ic50 = 50000^(1−x)`, and the geometric-mean ensemble combiner. Verified against the real `Class1AffinityPredictor` (mhcflurry 2.5.45, `models_class1_pan` 20200610) over 49 peptide × allele cases (lengths 5–15, 18 alleles, all ten networks): ensemble 2.3e-7, per network 1.4e-6 relative (float32 noise); against an independent numpy float64 oracle to 1e-9 (C# vs oracle 3.6e-15 with the full pack). The percent rank (`prediction_percentile`) of ten real-ensemble cases equals the real predictor's value exactly (6.296000000000002 for SIINFEKL / HLA-A\*02:01 … 71.24887500000001 for the 15-mer GILGFVFTLTVPSER; every case ≥ 1.06e-3 relative from a bin edge, so the step function is stable under the 1e-7 float32 IC50 noise), and the transform equals the loaded `HistogramPercentRankTransform` on 5 825 alleles × 357 values (2 079 525 values, difference 0) [15].

**Intentionally simplified:**

- **BIMAS tables beyond the bundled set and all SMM / SMMPMBEC matrices are caller-supplied**; **consequence:** a user who needs a BIMAS 10-mer table, a BIMAS allele outside the 41 bundled tables, or an IEDB SMM / SMMPMBEC matrix must supply it (the IEDB matrices through `iedb_smm_dump.py` + `LoadIedbSmmMatrix` from their own copy of the package, under that package's licence). BIMAS 10-mer tables are BLOCKED: the NIH BIMAS server, the Internet Archive, the Parker 1994 full text and the epytope package (8-/9-mers only) were all tried (Evidence file). The IEDB matrices are not embedded because of the NPOSL 3.0 copyleft (owner decision).
- The MHCflurry **ensemble weights** (~80 MB float32 across 10 networks) are **not embedded** for repo health; **consequence:** the pseudosequence table + forward-pass engine ship bundled (one network is embedded only as a test fixture), and the full ensemble is loaded from a caller-supplied MHCflurry weight pack via `LoadWeightPack`. The algorithm itself is exact (oracle-verified); only the weight payload is caller-supplied.

**Not implemented:**

- NetMHCpan-style trained models (the proprietary NetMHCpan-4.1 ANN) are not implemented; **users should rely on** an external tool for them.
- The MHCflurry **presentation / antigen-processing** models are **not implemented yet** (the affinity network is ported; MHCflurry is Apache-2.0 with open weights, so this is not a licence barrier); **users should rely on:** the bundled MHCflurry BA predictor for affinity, or an external tool (NetMHCpan / MHCflurry presentation / IEDB) for presentation-level scoring.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Class I length range = full NetMHCpan-4.1 window 8–14 | Resolved | Lengths 12–14 are valid for class I (was 8–11) | resolved | Reynisson 2020 class I 8–14; shared with ONCO-NEO-001 |
| 2 | BIMAS 8-/9-mer tables of 33 alleles bundled; other matrices caller-supplied | Resolved in part (audit round 1, 2026-12-23) | BIMAS 10-mers and other alleles still need a caller matrix; IEDB SMM / SMMPMBEC not embedded | accepted | the earlier "no redistributable, cross-verifiable BIMAS matrix is obtainable" was wrong (epytope 4.0.1, BSD-3-Clause, reproduces four published BIMAS scores); BIMAS 10-mers BLOCKED; IEDB package = NPOSL 3.0 copyleft, owner decision; IEDB-format matrices load with `LoadIedbSmmMatrix` |
| 2a | Two bundled labels are not IMGT-style alleles: `HLA-B*40` (two-digit group table) and `HLA-B*04:01` (epytope label) | Documented | A user asking for `HLA-B*40:01` gets the 4-digit table (epytope's `B_4001_9`), `HLA-B*40` the distinct group table | accepted | epytope names both tables `HLA-B*40:01` in its allele list; the NIH labels could not be read (server 502) |
| 3 | SMM score scale: `IC50 = 10^score` (IEDB), previously `50000^(1−score)` | Resolved (B26 review 2026-12-23) | The earlier doc applied the NN log50k transform to SMM; real SMM matrices give IC50s off by many orders of magnitude under it | resolved | IEDB `mhc_i` `SMMMatrix` code + live API reproduced to 4 digits; Peters & Sette 2005 fit log(IC50) |
| 4 | Non-standard residue in the peptide scores 0 (neutral) | Documented divergence | IEDB's own SMM tool raises on an invalid residue; here an unlisted residue is neutral (also what BIMAS does with ambiguous residues, coefficient 1.00) | accepted | caller-supplied matrices may legitimately omit residues |
| 5 | MHCflurry: peptides with non-standard residues (`X`, `*`, `B`, …) are rejected (`ArgumentException`) by the prediction entry points | Resolved (B26 review 2026-12-23, MHC-NN-001) | Previously scored through the X fallback although `Class1AffinityPredictor.predict` raises `ValueError` (`NaN` with `throw=False`); `EncodePeptide` itself stays the lenient encoder | resolved | mhcflurry 2.0.6/2.1.5/2.5.45 `class1_affinity_predictor.py`; live probe |
| 6 | MHCflurry: supported peptide length is 5–15 (not 8–15 or class I 8–14) | Verified | The window is the intersection over the networks' `supported_peptide_lengths` = (5, 15) for `models_class1_pan` 20200610 | accepted | live `Class1AffinityPredictor.supported_peptide_lengths`; the class I 8–14 gate of `ClassifyMhcBinding` is a separate, unchanged policy |
| 7 | MHCflurry: allele names are not normalised (exact table key) | Documented boundary | `HLA-A0201`, `A*02:01`, `HLA-A*02:01:01` are accepted by the reference through `normalize_allele_name`; here they need the canonical `HLA-A*02:01` | accepted | normalisation is MHC-WEIGHTS-001 (`MhcflurryWeightPack.NormalizeAlleleName`) |
| 8 | MHCflurry: weights are a caller-supplied pack (≈ 80 MB); activations fixed to tanh/sigmoid, dropout omitted | Documented boundary | All ten `models_class1_pan` 20200610 members have `tanh`/`sigmoid`/`Dropout(0.5)` (identity at inference) and no batch-norm; a future model family with other hyper-parameters would not be representable by pack v1 | accepted | Keras `network_json` of all ten members |
| 9 | MHCflurry percent rank: the table is the release's `percent_ranks.csv` (83 MB), caller-supplied; the 2.3.0 compact/JSON transform is not read | Documented boundary | `percent_ranks.csv` of `models_class1_pan` 20200610 loads; a `percent_ranks.json` / `CompactPercentRankTransform` (mhcflurry ≥ 2.5, release 2.3.0 with 39-residue pseudosequences) is another model family (pack v2) and is not read; allele aliases of mhcflurry's load-time `normalize_allele_name` (9 HLA columns, e.g. `HLA-C*02:01` ranks with `HLA-C*02:02` there) are not applied: the allele is an exact key | accepted | `percent_rank_transform.py` / `histogram_percent_rank_transform.py` / `percentile_calibration.py`; Evidence items 17-24 |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| IC50 = 50 nM | Weak | strict `<` strong cutoff [4] / INV-04 |
| IC50 = 500 nM | NonBinder | strict `<` weak cutoff [4] / INV-04 |
| %Rank = 0.5 (class I) | Weak | strict `<` [1] |
| %Rank = 2.0 (class I) | NonBinder | strict `<` [1] |
| IC50 ≤ 0 / NaN / ∞ | ArgumentOutOfRangeException | INV-01 |
| %Rank ∉ [0,100] / NaN | ArgumentOutOfRangeException | INV-02 |
| length out of class range | invalid / NonBinder | length gate [1][5] |

### 6.2 Limitations

The matrix-based predictor needs a coefficient matrix: bundled for the BIMAS 8-/9-mer tables of 33 alleles, otherwise caller-supplied (BIMAS 10-mers, other alleles and the IEDB SMM / SMMPMBEC matrices are not embedded; the NetMHCpan neural model and the MHCflurry presentation models are not implemented). The BIMAS half-life and SMM IC50 are only as good as the matrix and the independent-side-chain approximation (Parker 1994 reports accuracy "to within a factor of 5" [6]). Class I length range is the full NetMHCpan-4.1 window 8–14. %Rank cutoffs are the NetMHCpan-4.1 defaults; allele-specific cutoffs are not modeled.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// A caller-supplied NetMHCpan IC50 of 42 nM for a 9-mer on an HLA-A class I allele:
var s = OncologyAnalyzer.ClassifyMhcBinding(peptideLength: 9, ic50Nm: 42.0, OncologyAnalyzer.MhcClass.ClassI);
// s == BindingStrength.Strong  (length 9 valid; 42 < 50)

var r = OncologyAnalyzer.ClassifyBindingRank(0.5, OncologyAnalyzer.MhcClass.ClassI);
// r == BindingStrength.Weak  (0.5 is NOT < 0.5; 0.5 < 2)

// Bundled BIMAS table (HLA-A*02:01 9-mer; Parker 1994 coefficients):
var bimas = OncologyAnalyzer.LoadBundledBimasMatrix("HLA-A*02:01", 9);
double halfLife = OncologyAnalyzer.PredictBindingHalfLifeBimas("NLVPMVATV", bimas);
// halfLife ≈ 159.9696  (0.069 · 72 · 2.3 · 14)

// Opt-in SMM prediction from your own copy of the IEDB package (see the user workflow in 5.1):
var matrix = OncologyAnalyzer.LoadIedbSmmMatrix(File.ReadAllLines("mats/smm__HLA-A-0201-9.matrix.txt"));
var (ic50, strength) = OncologyAnalyzer.PredictAndClassifySmm("GILGFVFTL", matrix);
// SMM: IC50 = 10^(offset + Σ); chained into ClassifyBindingAffinity → Strong/Weak/NonBinder (48.65 nM → Strong).
// (A hand-built matrix: OncologyAnalyzer.LoadScoringMatrix(lines, PmhcScoringMethod.SmmIc50) with CONST=<offset> + RESIDUE=VALUE rows.)
```

**Numerical walk-through:** an SMM matrix with intercept 3.0 whose contributions for `GILGFVFTL` sum to −2.0 gives `score = 1.0` and `IC50 = 10^1 = 10 nM` → Strong; a peptide matching none of the listed residues scores the intercept 3.0 → `IC50 = 10^3 = 1000 nM` → NonBinder; a score of 2.0 gives 100 nM → Weak. A BIMAS matrix with constant 10 and coefficients 2.0, 3.0, 1.5 for `LMV` gives `T½ = 10 · (2·3·1.5) = 90`.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_ClassifyMhcBinding_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ClassifyMhcBinding_Tests.cs) — covers `INV-01`–`INV-07`
- Tests (bundled BIMAS tables): [OncologyAnalyzer_BundledBimasMatrix_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_BundledBimasMatrix_Tests.cs) — hash of all 7,261 values, inventory, Parker anchors, whole-peptide scores (epytope formula and four published BIMAS scores), allele spellings, errors, immutability
- Tests (IEDB SMM dump, opt-in `[Explicit]`, `SEQERON_IEDB_SMM_DIR`): [OncologyAnalyzer_IedbSmmDump_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_IedbSmmDump_Tests.cs)
- Oracles: `tools/review/oracles/B26/bimas_tables.py` (epytope → resource converter and verifier), `tools/review/oracles/B26/iedb_smm_dump.py` (IEDB package → matrix text + expected IC50s), `tools/review/oracles/B26/mhc_smm_oracle.py`, `tools/review/oracles/B26/mhc_nn_oracle.py` (MHCflurry forward pass), `tools/review/oracles/B26/mhc_percent_rank_oracle.py` (percent-rank transform; `synthetic` prints the CI table and every pinned probe, `real --models DIR --mhcflurry` the `prediction_percentile` of the [Explicit] cases)
- Tests (MHCflurry predictor): [MhcflurryAffinityPredictor_PredictIc50_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/MhcflurryAffinityPredictor_PredictIc50_Tests.cs) — encoders (BLOSUM62 441 cells, layouts for every length 5–15), pseudosequence table (sha256 of the release file), `to_ic50`, 49-case single-network parity against the independent oracle and the real mhcflurry model, geometric-mean ensemble with distinct networks, input contract, `LoadWeightPack` robustness, strict-threshold predict→classify chain, concurrency
- Evidence: [ONCO-MHC-001-Evidence.md](../../../docs/Evidence/ONCO-MHC-001-Evidence.md)
- Related algorithms: [Neoantigen peptide windowing (ONCO-NEO-001)](../../Evidence/ONCO-NEO-001-Evidence.md)

## 8. References

1. Reynisson B, Alvarez B, Paul S, Peters B, Nielsen M. 2020. NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. *Nucleic Acids Research* 48(W1):W449–W454. https://doi.org/10.1093/nar/gkaa379
2. Sette A, Vitiello A, Reherman B, et al. 1994. The relationship between class I binding affinity and immunogenicity of potential cytotoxic T cell epitopes. *Journal of Immunology* 153(12):5586–5592. https://pubmed.ncbi.nlm.nih.gov/7527444/
3. Roomp K, Antes I, Lengauer T. 2010. Predicting MHC class I epitopes in large datasets. *BMC Bioinformatics* 11:90. https://doi.org/10.1186/1471-2105-11-90
4. IEDB. What thresholds (cut-offs) should I use for MHC class I and II binding predictions. Accessed 2026-06-14. https://help.iedb.org/hc/en-us/articles/114094152371-What-thresholds-cut-offs-should-I-use-for-MHC-class-I-and-II-binding-predictions
5. IEDB. T Cell Epitopes - MHC Class II Binding Prediction Tools Description. Accessed 2026-06-14. https://help.iedb.org/hc/en-us/articles/114094151731-T-Cell-Epitopes-MHC-Class-II-Binding-Prediction-Tools-Description
6. Parker KC, Bednarek MA, Coligan JE. 1994. Scheme for ranking potential HLA-A2 binding peptides based on independent binding of individual peptide side-chains. *Journal of Immunology* 152(1):163–175. https://pubmed.ncbi.nlm.nih.gov/8254189/
7. BIMAS — Information & background on the HLA peptide motif searches (NIH/CIT/CBEL; R. Taylor & K. Parker). Accessed 2026-06-25 (server retired; via Internet Archive). https://web.archive.org/web/20041016022153/http://www-bimas.cit.nih.gov/molbio/hla_bind/hla_motif_search_info.html
8. Peters B, Sette A. 2005. Generating quantitative models describing the sequence specificity of biological processes with the stabilized matrix method. *BMC Bioinformatics* 6:132. https://doi.org/10.1186/1471-2105-6-132
9. IEDB `mhc_i` standalone package IEDB_MHC_I-3.1.7 (MD5 verified), `mhc_i/src/seqpredictor.py`, class `SMMMatrix` (`load_text_file`, `predict_peptide_list`: `score = offset + Σ mat[aa][pos]`; `score = math.pow(10, score)`; unit "IC50 (nM)") and `mhc_i/data/.../smm/HLA-A-0201-9.cpickle`; live IEDB web API `https://tools-cluster-interface.iedb.org/tools_api/mhci/` (`method=smm`). Accessed 2026-12-23. https://downloads.iedb.org/tools/mhci/LATEST/ . (The `log50k` linearisation `1 − log(IC50)/log(50000)` restated in D. Farrell, https://dmnfarrell.github.io/bioinformatics/mhclearning, is the *neural-network* target transform, not the SMM scale.)
10. O'Donnell TJ, Rubinsteyn A, Laserson U. 2020. MHCflurry 2.0: Improved Pan-Allele Prediction of MHC Class I-Presented Peptides by Incorporating Antigen Processing. *Cell Systems* 11(1):42–48.e7. https://doi.org/10.1016/j.cels.2020.06.010
11. MHCflurry source code and trained models (Apache License 2.0), OpenVax; `mhcflurry` 2.1.5, `models_class1_pan` release 20200610. Accessed 2026-06-25. https://github.com/openvax/mhcflurry ; licence https://github.com/openvax/mhcflurry/blob/master/LICENSE
12. epytope 4.0.1 (Schubert B, Walzer M, Brachvogel H-P, Szolek A, Mohr C, Kohlbacher O), BSD-3-Clause: `epytope/Data/pssms/bimas/mat/*.py`, `EpitopePrediction/PSSM.py`. Wheel sha256 `5c7a94222f2d1a189a1a0baf990f794b108e7937a8cba7064d23a3c0203b3c12`. Accessed 2026-12-23. https://pypi.org/project/epytope/4.0.1/ ; https://github.com/KohlbacherLab/epytope
13. Shao G, Liu Q, Yang L. 2020. Prediction and identification of novel HLA-A\*0201-restricted cytotoxic T lymphocyte epitopes from endocan. *Journal of Inflammation* 17:10, Table 1 (BIMAS scores 437.482, 257.342, 19.425, 6.916; CC0). Accessed 2026-12-23. https://doi.org/10.1186/s12950-020-00240-w
14. Non-Profit Open Software License 3.0, §1(a)/(b)/(c), §5, §17(a)/(d): `mhc_i/LIAI_license.txt` of IEDB_MHC_I-3.1.7 and https://opensource.org/license/nposl-3-0 . Accessed 2026-12-23. The exact reading is in the Evidence file (SMM section, item 8).
15. MHCflurry percent-rank transform (Apache License 2.0), OpenVax: `mhcflurry/percent_rank_transform.py` (2.0.6, 2.1.5), `histogram_percent_rank_transform.py` (2.5.45, master), `class1_affinity_predictor.py` (`percentile_ranks`, `percent_rank_calibrated_allele`, `predict_to_dataframe`, `calibrate_percentile_ranks`), `percentile_calibration.py`. Accessed 2026-12-23. https://github.com/openvax/mhcflurry
