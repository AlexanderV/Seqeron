# Domain Prediction

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinMotif |
| Test Unit ID | PROTMOTIF-DOMAIN-001 |
| Related Projects | Seqeron.Genomics |
| Implementation Status | Production (domains: exact PROSITE patterns) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

This document covers domain prediction by signature matching in `ProteinMotifFinder`. Signal-peptide prediction (PROTMOTIF-SP-001, von Heijne weight matrix) has its own page: [Signal_Peptide_Prediction](./Signal_Peptide_Prediction.md). The domain helper (`FindDomains`) searches protein sequences for the conserved domains that have an **exact, citable PROSITE PATTERN**: Zinc Finger C2H2 (PROSITE PS00028 [5]), WD-repeats (PROSITE PS00678 [7], newly made exact — it replaced a prior ad-hoc regex), the protein kinase ATP-binding region (PROSITE PS00107 [10]), and the Walker A / ATP-GTP-binding P-loop (PROSITE PS00017 [6]). The SH3 (PROSITE PS50002) and PDZ (PROSITE PS50106) domains have **only weight-matrix PROFILES — no deterministic pattern — and are therefore intentionally not detected** (a profile/HMM cannot be reproduced as an exact regex without fabricating a signature).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Protein domains are recurring structural and functional units whose conserved signatures can support functional annotation when they are detected in sequence data. Signature-based domain finding uses characteristic residue patterns as a lightweight alternative to richer family models such as Pfam profile HMMs (El-Gebali et al., 2019).

### 2.2 Core Model

The documented model is exact matching against the **verbatim PROSITE PATTERN** for each detected domain:

| Domain Type | PROSITE PATTERN (verbatim) | Accession | Evidence |
|-------------|----------------------------|-----------|----------|
| Zinc Finger C2H2 | `C-x(2,4)-C-x(3)-[LIVMFYWC]-x(8)-H-x(3,5)-H` | PS00028 (PF00096) | PROSITE PS00028 [5]; Krishna et al. (2003) [2] |
| WD-repeats | `[LIVMSTAC]-[LIVMFYWSTAGC]-[LIMSTAG]-[LIVMSTAGC]-x(2)-[DN]-x-{P}-[LIVMWSTAC]-{DP}-[LIVMFSTAG]-W-[DEN]-[LIVMFSTAGCN]` | PS00678 (PF00400) | PROSITE PS00678 [7] |
| Protein kinase ATP-binding region | `[LIV]-G-{P}-G-{P}-[FYWMGSTNH]-[SGA]-{PW}-[LIVCAT]-{PD}-x-[GSTACLIVMFY]-x(5,18)-[LIVMFYWCSTAR]-[AIVP]-[LIVMFAGCKR]-K` | PS00107 (PF00069) | PROSITE PS00107 [10] |
| P-loop / Walker A | `[AG]-x(4)-G-K-[ST]` | PS00017 (no single Pfam family) | PROSITE PS00017 [6]; Walker et al. (1982) [1] |

**The P-loop is not a protein kinase signature.** PDOC00017 lists it for ATP synthases, myosins, GTPases (Ras, EF-Tu), ABC transporters and helicases, and states that in protein kinases "the flexible loop exists in a slightly different form". Kinases are therefore detected with PS00107, and P-loop hits carry the PROSITE accession.

**Profile-only domains (not detected):** SH3 (PROSITE PS50002) and PDZ (PROSITE PS50106) are weight-matrix profiles with no deterministic pattern. They cannot be reproduced as an exact regex and are intentionally excluded; the Pfam HMM families PF00018 (SH3), PF00595 (PDZ), and the full WD40 family PF00400 are trained models, detected by `FindDomainsByHmm` (see Profile_HMM_Domain_Detection.md).

The PROSITE→regex translation follows the official ScanProsite syntax rules [8]: `-` separators dropped, `x`→`.`, `x(n)`→`.{n}`, `x(m,n)`→`.{m,n}`, `[..]` kept, `{X}`→`[^X]`, `<`/`>`→`^`/`$`. PS00678 is a 14-element signature spanning **15 residues** (the `x(2)` element covers two positions). Each detected pattern is reproduced exactly; this is a faithful pattern screen, narrower than the full Pfam profile HMM.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-DOMAIN-01 | The conserved residues encoded in the listed signatures are sufficient to identify the intended domain family in the scanned sequence. | True domains can be missed when they diverge from the signature, and unrelated sequences can match by chance. |
| ASM-DOMAIN-02 | Short consensus patterns are acceptable surrogates for richer family models such as profile HMMs. | Sensitivity and specificity are lower than a Pfam-style profile search. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-DOMAIN-01 | For a fixed sequence and fixed signature library, the set of signature hits is deterministic. | Exact pattern matching has no stochastic step. |
| INV-DOMAIN-02 | Every reported hit spans a contiguous subsequence that satisfies one complete signature from the library. | Each domain call is defined by one full consensus pattern match. |
| INV-DOMAIN-03 | Signature matching is heuristic and does not guarantee absence of false positives or false negatives. | Consensus patterns capture only part of domain family variation. |

### 2.5 Comparison with Related Methods

| Aspect | Signature Matching in This Document | Pfam Profile Search |
|--------|------------------------------------|---------------------|
| Model | Short residue patterns | Profile HMM family model |
| Coverage | Limited to the listed signatures | Broad family-level coverage |
| Output | Presence of a matching signature span | Family assignment from a learned profile |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `proteinSequence` | `string` | required | Protein sequence scanned for the four exact-PROSITE-pattern domain signatures | Null or empty input yields no results; matching is case-insensitive after uppercasing |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Name` | `string` | Domain label such as `Zinc Finger C2H2` or `P-loop (Walker A)` |
| `Accession` | `string` | Pfam accession of the family, or the PROSITE accession `PS00017` for the P-loop |
| `Start` | `int` | Inclusive 0-based start coordinate of the matched signature |
| `End` | `int` | Inclusive 0-based end coordinate of the matched signature |
| `Score` | `double` | Positive score inherited from the underlying motif match |
| `Description` | `string` | Repository description for the detected domain type |

### 3.3 Preconditions and Validation

`FindDomains(...)` returns an empty sequence for null or empty input. The protein sequence is uppercased before matching. Domain coordinates are reported as inclusive 0-based indexes. The repository does not perform full amino-acid alphabet validation beyond the pattern-matching and residue-set checks used internally.

## 4. Algorithm

### 4.1 High-Level Steps

1. Convert the input protein sequence to uppercase.
2. Evaluate each hard-coded domain signature against the full sequence.
3. Wrap each signature hit as a `ProteinDomain` with its repository metadata.
4. Return the union of all domain hits.

### 4.2 Decision Rules / Reference Tables

| Domain | Accession | Matching Rule (translated regex) |
|--------|-----------|---------------|
| Zinc Finger C2H2 | `PF00096` | `C.{2,4}C.{3}[LIVMFYWC].{8}H.{3,5}H` |
| WD40 Repeat | `PF00400` | `[LIVMSTAC][LIVMFYWSTAGC][LIMSTAG][LIVMSTAGC].{2}[DN].[^P][LIVMWSTAC][^DP][LIVMFSTAG]W[DEN][LIVMFSTAGCN]` |
| Protein Kinase ATP-binding | `PF00069` | `[LIV]G[^P]G[^P][FYWMGSTNH][SGA][^PW][LIVCAT][^PD].[GSTACLIVMFY].{5,18}[LIVMFYWCSTAR][AIVP][LIVMFAGCKR]K` |
| P-loop (Walker A) | `PS00017` | `[AG].{4}GK[ST]` |

The regexes above are the plain translations; scanning also accepts `B` where N or D is allowed and `Z` where Q or E is allowed, as `ps_scan` does.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `FindDomains(...)` | `O(n x d)` | `O(1)` plus output | `n` = sequence length, `d = 4` exact PROSITE patterns |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ProteinMotifFinder.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs)

- `ProteinMotifFinder.FindDomains(string)`: scans the sequence against the four exact PROSITE patterns (PS00028, PS00678, PS00107, PS00017) and emits `ProteinDomain` values.

### 5.2 Current Behavior

Repository-specific behavior confirmed by source and tests:

- `FindDomains(...)` delegates each domain signature to `FindMotifByProsite(...)` (ps_scan semantics), so `ProteinDomain.Score` is the same information-content score used by motif matches.
- `FindDomains(...)` emits only `Zinc Finger C2H2`, `WD40 Repeat`, `Protein Kinase ATP-binding` and `P-loop (Walker A)` hits, with accessions `PF00096`, `PF00400`, `PF00069` and `PS00017`. SH3/PDZ are not emitted (profile-only).
- Returned domain coordinates are inclusive 0-based indexes inherited from `MotifMatch.Start` and `MotifMatch.End`.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Exact matching of the verbatim PROSITE PATTERNS PS00028 (zinc finger C2H2), PS00678 (WD-repeats), PS00107 (protein kinase ATP-binding region), and PS00017 (P-loop / Walker A), translated to regex by the official ScanProsite syntax rules [8].
- Deterministic reporting of the full matched signature span for each detected pattern.

**Intentionally simplified:**

- A deterministic PROSITE pattern is shorter and more permissive than the full Pfam profile HMM; **consequence:** remote homologs and family context outside the short signature are not modeled, and the pattern can match sequences that do not fold into the domain (honest residual).
- Only domains with an exact PROSITE pattern are included; **consequence:** other domain classes are silently outside scope.
- Reported scores come from the repository's generic motif-scoring helper rather than a domain-specific confidence model; **consequence:** scores are internal match-strength indicators, not calibrated domain probabilities.

**Not implemented:**

- SH3 (PROSITE PS50002) and PDZ (PROSITE PS50106) domain detection; these are weight-matrix **profiles** with no deterministic pattern and are intentionally not reproduced as a fabricated regex; **users should rely on:** `FindDomainsByHmm` (Pfam PF00018/PF00595).
- The other PROSITE pattern entries; **users should rely on:** `FindPrositeEntryMatches` with a downloaded `prosite.dat` (PROSITE_Pattern_Matching.md §4.4).
- Pfam profile-HMM searches (three families are bundled, the full library is not); **users should rely on:** `FindDomainsByHmm`, or `Plan7ProfileHmm.HmmSearch` with a downloaded Pfam `.hmm` file. Other InterPro member databases need external tools.
- Domain boundaries beyond the matched signature span; **users should rely on:** the domain envelopes of `FindDomainsByHmm` / `FindDomainEnvelopes` (SH3, PDZ, WD40) or of `Plan7ProfileHmm.HmmSearch` with the `.hmm` file of the family.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Exact PROSITE patterns are used in place of full Pfam profile HMMs | Limitation | Some true domains can be missed and some chance matches reported (a pattern is more permissive than the trained HMM) | accepted | The patterns themselves are reproduced verbatim from PROSITE; SH3/PDZ (profile-only) are excluded rather than fabricated |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Null or empty sequence | Returns no domains | `FindDomains(...)` yields no results for null or empty input |
| Lowercase or mixed-case protein sequence | Same result as uppercase input | The sequence is uppercased before matching |
| Sequence with multiple independent signatures | Returns one `ProteinDomain` per signature hit | Each signature is scanned independently |

### 6.2 Limitations

The domain helper is a compact signature scanner, not a full family annotation engine. It does not model broader sequence context or external calibration data, so results should be interpreted as lightweight annotations rather than full proteome-scale annotation outputs.

## 8. References

1. Walker JE, Saraste M, Runswick MJ, Gay NJ. Distantly related sequences in the alpha- and beta-subunits of ATP synthase, myosin, kinases and other ATP-requiring enzymes and a common nucleotide binding fold. The EMBO Journal. https://doi.org/10.1002/j.1460-2075.1982.tb01276.x
2. Krishna SS, Majumdar I, Grishin NV. Structural classification of zinc fingers. Nucleic Acids Research. https://doi.org/10.1093/nar/gkg161
3. Hulo N, Bairoch A, Bulliard V, et al. The PROSITE database. Nucleic Acids Research. https://doi.org/10.1093/nar/gkj063
4. El-Gebali S, Mistry J, Bateman A, et al. The Pfam protein families database in 2019. Nucleic Acids Research. https://doi.org/10.1093/nar/gky995
5. PROSITE PS00028. Zinc finger C2H2 type. https://prosite.expasy.org/PS00028
6. PROSITE PS00017. ATP/GTP-binding site motif A. https://prosite.expasy.org/PS00017
7. PROSITE PS00678. Trp-Asp (WD) repeats signature (WD_REPEATS_1). https://prosite.expasy.org/PS00678
8. PROSITE / ScanProsite pattern syntax documentation. https://prosite.expasy.org/scanprosite/scanprosite_doc.html
9. UniProt P62873 (GBB1_HUMAN), G protein subunit beta-1 (WD40 β-propeller). https://www.uniprot.org/uniprotkb/P62873
10. PROSITE PS00107 / PDOC00100. Protein kinases ATP-binding region signature. https://prosite.expasy.org/PS00107
