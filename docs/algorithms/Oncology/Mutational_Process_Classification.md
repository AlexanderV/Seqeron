# Mutational Process Classification

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology / Mutational Signatures |
| Test Unit ID | ONCO-SIG-004 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production |
| Last Reviewed | 2026-12-25 (B23 review: aetiology map completed, legacy labels, input checks) |

## 1. Overview

Given the per-signature exposures (activities) returned by signature fitting, this algorithm classifies which
**mutational processes** (mutagenic aetiologies) are active in a tumour. Each COSMIC SBS signature has a
proposed aetiology (e.g. SBS4 = tobacco smoking, SBS2/SBS13 = APOBEC) [3]. Exposures are converted to
normalized relative contributions; signatures contributing below a fixed cutoff are discarded; the survivors
are mapped to their processes and aggregated, and the process with the largest aggregated contribution is the
dominant process. It is a deterministic, threshold-driven classification built on the deconstructSigs
presence rule [1] and the COSMIC SBS→aetiology map [3].

Signature labels of older COSMIC releases are accepted as well: `SBS7`, `SBS10` and `SBS22` (the v3.0-v3.3
labels that were later split, whose children all carry one aetiology) and the v2 `Signature.N` labels
(`Signature 7`, `Signature_7`, `Signature.7` are the same label), but only for the v2 signatures for which the
COSMIC v2 catalogue states an aetiology — the v2 numbering and the SBS numbering are not one to one
(`OncologyAnalyzer.SignatureLabelAliases`, with the quoted source per entry).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Mutational signatures are characteristic patterns of single-base substitutions imprinted on a genome by
distinct mutagenic processes. The COSMIC catalogue enumerates SBS signatures and assigns each a proposed
aetiology [3][4]. Signature *fitting* (ONCO-SIG-002) decomposes an observed catalogue into a non-negative
combination of reference signatures, yielding an exposure per signature. Translating those exposures into a
statement of which biological processes are active requires (a) a presence rule that separates real activity
from fitting noise, and (b) the signature→aetiology map.

### 2.2 Core Model

Let exposures be `{(sᵢ, eᵢ)}` with `eᵢ ≥ 0`. Define the total `T = Σ eᵢ` and the normalized relative
contribution `wᵢ = eᵢ / T` (deconstructSigs: "the weights W are normalized between 0 and 1") [1]. A signature
is **present/active** iff `wᵢ ≥ τ`, where `τ = 0.06` is the deconstructSigs cutoff — "any signature with
Wᵢ < 6% is excluded" [1]; the reference code applies `weights[weights < signature.cutoff] <- 0` with default
`signature.cutoff = 0.06` [2]. The comparison is strict less-than, so `wᵢ = 0.06` is retained [2].

Each surviving signature is mapped to a process `p(sᵢ)` via the COSMIC aetiology map [3]. The aggregated
contribution of a process P is `C(P) = Σ_{i: p(sᵢ)=P, wᵢ≥τ} wᵢ` (additive weights) [1]. The **active set** is
`{P : C(P) > 0}` and the **dominant process** is `argmax_P C(P)`.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | A process's contribution is the **sum** of its member signatures' surviving contributions (additive weights) | Non-additive aggregation would change per-process totals and the dominant call |
| ASM-02 | The 6% cutoff is applied per signature, then aggregated by process (matching deconstructSigs, which operates per signature) | Applying the cutoff to per-process totals would change which signatures survive |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Each surviving `wᵢ ∈ [0,1]`; Σ surviving contributions ≤ 1 | `wᵢ = eᵢ/T` with `eᵢ ≥ 0, T = Σeᵢ`; sub-cutoff dropped [1] |
| INV-02 | A signature is active iff `wᵢ ≥ 0.06` (strict `<` excludes; 0.06 retained) | deconstructSigs `weights < signature.cutoff`, cutoff 0.06 [1][2] |
| INV-03 | `C(P) = Σ` surviving member contributions | additive weights [1] + ASM-01 |
| INV-04 | Dominant = active process with max `C(P)`; `Unknown` when none active | derivation |
| INV-05 | `T = 0` ⇒ no active processes, dominant = `Unknown` | normalization undefined for zero total |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `exposures` | `IReadOnlyList<(string Signature, double Exposure)>` | required | Per-signature COSMIC label + non-negative activity | non-null; labels non-null; exposures ≥ 0 |
| `contributionCutoff` | `double` | `0.06` | Minimum normalized contribution to be active | `[0, 1)` |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `ActiveProcesses` | `IReadOnlyList<ProcessActivity>` | Active processes (descending contribution, then process enum); each carries the summed contribution ∈ [0,1] |
| `DominantProcess` | `MutationalProcess` | Active process with largest contribution, or `Unknown` when none |

### 3.3 Preconditions and Validation

`exposures` null → `ArgumentNullException`; a null label → `ArgumentNullException`; an exposure that is
negative or not finite (NaN, ±∞), or a set of finite exposures whose sum is not finite, → `ArgumentException`
(an infinite exposure made every contribution 0 and the result silently empty); `contributionCutoff` NaN or
outside `[0, 1)` → `ArgumentOutOfRangeException`. An empty
list, or one whose total is 0, yields an empty active set and `Unknown` dominant. Signature-label matching is
case-insensitive; labels outside the COSMIC map resolve to `Unknown` and contribute to no recognized process.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate inputs; compute total `T = Σ eᵢ`.
2. If `T ≤ 0`, return empty active set and `Unknown` dominant (INV-05).
3. For each signature: `wᵢ = eᵢ / T`; skip if `wᵢ < τ` (cutoff), if `wᵢ = 0` (absent signature, even when τ = 0), or if its process is `Unknown`.
4. Accumulate surviving `wᵢ` into a per-process sum.
5. Order active processes by descending contribution (then by process enum); dominant = first.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

**Presence cutoff:** `τ = 0.06` (deconstructSigs `signature.cutoff`) [1][2].

**COSMIC SBS → process map** (every COSMIC v3.6 SBS signature with a non-"Unknown" proposed aetiology; strings verbatim from the COSMIC SBS page, opened 2026-12-23) [3]:

| Process (enum) | SBS signatures | COSMIC aetiology string |
|----------------|----------------|--------------------------|
| Aging (clock-like) | SBS1, SBS5 | "Spontaneous deamination of 5-methylcytosine (clock-like signature)"; "Unknown (clock-like signature)" |
| APOBEC | SBS2, SBS13 | "Activity of APOBEC family of cytidine deaminases" |
| TobaccoSmoking | SBS4, SBS92, SBS100, SBS109 | "Tobacco smoking" |
| UltravioletLight | SBS7a-d, SBS38 | "Ultraviolet light exposure"; "Indirect effect of ultraviolet light" |
| MismatchRepairDeficiency | SBS6, SBS15, SBS21, SBS26, SBS44; SBS14; SBS20 | "Defective DNA mismatch repair"; SBS14 "Concurrent polymerase epsilon mutation and defective DNA mismatch repair"; SBS20 "Concurrent POLD1 mutations and defective DNA mismatch repair" |
| HomologousRecombinationDeficiency | SBS3 | "Defective homologous recombination DNA damage repair" |
| PolymeraseProofreadingDeficiency | SBS10a, SBS10b; SBS10c, SBS10d | "Polymerase epsilon exonuclease domain mutations"; "Defective POLD1 proofreading" |
| PolymeraseEtaHypermutation | SBS9 | "Polimerase eta somatic hypermutation activity" (sic) |
| ReactiveOxygenSpecies | SBS18 | "Damage by reactive oxygen species" |
| ActivationInducedDeaminase | SBS84, SBS85 | "Activity of activation-induced cytidine deaminase (AID)"; "Indirect effects of ..." |
| BaseExcisionRepairDeficiency | SBS30, SBS36 | "Defective DNA base excision repair due to NTHL1 / MUTYH mutations" |
| TemozolomideTreatment | SBS11 | "Temozolomide treatment" |
| PlatinumChemotherapy | SBS31, SBS35 | "Platinum chemotherapy treatment" |
| ThiopurineTreatment | SBS32, SBS87 | "Azathioprine treatment"; "Thiopurine chemotherapy treatment" |
| OtherChemotherapyOrDrugExposure | SBS25, SBS86, SBS90, SBS99, SBS113 | "Chemotherapy treatment"; "Unknown chemotherapy treatment"; "Duocarmycin exposure"; "Melphalan exposure"; "Ganciclovir exposure" |
| AristolochicAcid / Aflatoxin / TobaccoChewing / Haloalkane / Colibactin | SBS22a-c / SBS24 / SBS29 / SBS42 / SBS88 | the corresponding exposure strings |
| SequencingArtefact | SBS27, SBS43, SBS45-SBS60, SBS95 | "Artefact" |
| Unknown (excluded) | SBS8, 12, 16, 17a/b, 19, 23, 28, 33, 34, 37, 39, 40a-c, 41, 89, 91, 93, 94, 96-98, 101-108, 110-112 | "Unknown" |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `ClassifyMutationalProcess` | O(k log k) | O(k) | k signatures; the log k is the final ordering of the processes that are active, at most the 21 of the enum (effectively O(k)) |
| `GetMutationalProcess` | O(1) | O(1) | dictionary lookup |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Signatures.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs)

- `OncologyAnalyzer.ClassifyMutationalProcess(exposures, contributionCutoff)`: normalizes exposures, applies the 6% cutoff, aggregates surviving contributions by COSMIC process, returns active set + dominant.
- `OncologyAnalyzer.GetMutationalProcess(signatureLabel)`: case-insensitive COSMIC SBS label → `MutationalProcess`.

### 5.2 Current Behavior

The cutoff is applied to per-signature normalized contributions (matching deconstructSigs, which operates per
signature), then survivors are grouped by process. Surviving contributions can sum to less than 1 because
sub-cutoff mass is dropped (deconstructSigs attributes the remainder to "unknown") [1]. Signatures mapping to
`Unknown` (unmapped aetiology) are excluded from the active set. This is not a search/matching unit, so the
repository suffix tree is not applicable.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Normalized relative contributions `wᵢ = eᵢ / Σe` [1].
- Presence cutoff `τ = 0.06` with strict `<` (a 0.06 contribution is retained) [1][2].
- COSMIC v3.6 SBS→aetiology map for all signatures with a known proposed aetiology (see §4.2) [3].
- deconstructSigs semantics: weights `w/sum(w)`, `weights[weights < cutoff] <- 0`, no renormalization afterwards (`unknown <- 1 - sum(weights)`) [2]; a zero weight is an absent signature.

**Intentionally simplified:**

- Signatures that COSMIC itself lists with aetiology "Unknown" resolve to `Unknown`. Aetiologies are grouped into enum categories (e.g. SBS10a-d proofreading deficiency, SBS31/35 platinum); the grouping is a design choice, the per-label aetiology is verbatim COSMIC.
- Of the COSMIC v2 signatures, only those with a stated aetiology are mapped (`SignatureLabelAliases`, §1); the other
  15 v2 labels resolve to `Unknown` on purpose, because the v2 and the SBS numbering are not one to one.

**Not implemented:**

- A presence rule read off the bootstrap confidence interval (e.g. "lower bound > 0"). None of the sources read for
  this unit states such a rule: the presence decisions of MSA `run_NNLS.py` are contribution thresholds
  (`weak_threshold`, `strong_threshold`), deconstructSigs uses the 6 % cut-off below, and sigminer tests a threshold
  on the replicate exposures rather than the interval; the papers behind them were not re-read for this question. It
  would also not be the same decision as the cut-off above (a signature with a narrow interval around 1 % of the
  burden would become "present"). The confidence-based presence rule that *is* sourced is sigminer
  `report_bootstrap_p_value` after Huang et al. 2018 [5]: the one-sided test that a signature's mean relative
  exposure over the bootstrap replicates exceeds a threshold θ (default θ ∈ {0.01, 0.05, 0.1}), which this library
  implements as `OncologyAnalyzer.BootstrapExposurePValues` (ONCO-SIG-003). **Users should rely on:** that
  function for a presence decision with confidence, and on
  `OncologyAnalyzer.BootstrapExposures` for the interval of an exposure; the 6 % cutoff here is the
  deconstructSigs point-estimate rule and stays as it is.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| All-zero exposures | empty active set, `Unknown` dominant | T = 0, normalization undefined (INV-05) |
| Empty exposure list | empty active set, `Unknown` dominant | T = 0 |
| Contribution exactly 0.06 | retained | strict `<` cutoff [2] |
| Contribution just below 0.06 | excluded | `weights < signature.cutoff` [2] |
| Unmapped SBS label | contributes to no process | COSMIC unknown aetiology |
| Negative, NaN or infinite exposure, or a total that overflows | `ArgumentException` | invalid input; the result would silently be empty |

### 6.2 Limitations

Aetiology assignments follow the caller-independent COSMIC catalogue; the method does not validate that the
supplied labels correspond to genuine COSMIC profiles (profiles are caller-supplied during fitting). The 6%
cutoff is the deconstructSigs default; thresholds tuned for other panels can be passed explicitly.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var exposures = new (string, double)[]
{
    ("SBS2", 50), ("SBS13", 30), ("SBS1", 15), ("SBS4", 5)
};
var result = OncologyAnalyzer.ClassifyMutationalProcess(exposures);
// normalized: SBS2 0.50, SBS13 0.30, SBS1 0.15, SBS4 0.05 (< 0.06 → dropped)
// APOBEC = 0.80, Aging = 0.15; DominantProcess == MutationalProcess.Apobec
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_ClassifyMutationalProcess_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ClassifyMutationalProcess_Tests.cs) — covers INV-01..INV-05
- Tests: [OncologyAnalyzer_SignatureChainOracle_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SignatureChainOracle_Tests.cs) — the classification at the end of the chain variants → catalog → normalisation → extraction → matching → refit → bootstrap, against the original programs
- Evidence: [ONCO-SIG-004-Evidence.md](../../../docs/Evidence/ONCO-SIG-004-Evidence.md)
- Related algorithms: [Mutational_Signature_Fitting](Mutational_Signature_Fitting.md), [Mutational_Signature_Exposure_Bootstrap](Mutational_Signature_Exposure_Bootstrap.md)

## 8. References

1. Rosenthal R, McGranahan N, Herrero J, Taylor BS, Swanton C. 2016. deconstructSigs: delineating mutational processes in single tumors distinguishes DNA repair deficiencies and patterns of carcinoma evolution. *Genome Biology* 17:31. https://doi.org/10.1186/s13059-016-0893-4
2. deconstructSigs reference implementation, `whichSignatures.R` (`signature.cutoff = 0.06`; `weights[weights < signature.cutoff] <- 0`). https://github.com/raerose01/deconstructSigs/blob/master/R/whichSignatures.R
3. COSMIC Mutational Signatures — SBS (proposed aetiologies). Wellcome Sanger Institute. https://cancer.sanger.ac.uk/signatures/sbs/
4. Alexandrov LB, Kim J, Haradhvala NJ, et al. 2020. The repertoire of mutational signatures in human cancer. *Nature* 578(7793):94–101. https://doi.org/10.1038/s41586-020-1943-3
5. Huang X, Wojtowicz D, Przytycka TM. 2018. Detecting presence of mutational signatures in cancer with confidence. *Bioinformatics* 34(2):330–337. https://doi.org/10.1093/bioinformatics/btx604 (the citation is the one in the sigminer source of `sig_fit_bootstrap` / `report_bootstrap_p_value`, the presence rule of ONCO-SIG-003; the paper itself was not opened for this review)
