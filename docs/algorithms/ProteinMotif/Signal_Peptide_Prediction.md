# Signal Peptide Cleavage-Site Prediction (von Heijne Weight Matrix)

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinMotif |
| Test Unit ID | PROTMOTIF-SP-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Predicts the cleavage site between an N-terminal signal peptide and the mature secreted/membrane protein, using von Heijne's (1986) position-specific weight-matrix method [1]. Each candidate position is scored by summing log-odds residue weights over a 15-residue window (positions −13..+2 relative to the cleavage site), and the highest-scoring position is reported as the predicted mature-protein start. The scores equal those of the EMBOSS `sigcleave` reference program [2][3] at every site with 13 upstream residues, using the eukaryotic (161-sequence) matrix by default and the prokaryotic (36-sequence) matrix on request. The method is a statistical heuristic: it always returns a best site for a sequence of at least 15 residues, and a configurable weight threshold (default 3.5) flags whether that site is a likely signal peptide [2]. Two published procedures are available: the whole-chain scan of `sigcleave` (default) and the original one of von Heijne, which searches the first 40 positions (`SignalPeptideScanOptions.VonHeijne1986`). **Use the second one to decide whether a protein has a signal peptide** (§6.2).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Secretory and membrane proteins carry a transient N-terminal signal peptide that is removed by signal peptidase after translocation. The cleavage site shows a conserved pattern of small residues at positions −1 and −3 (the "(−3,−1) rule") and a hydrophobic core upstream [1]. von Heijne (1986) captured this pattern as a residue-frequency matrix over the 15 positions flanking the cleavage site [1].

### 2.2 Core Model

For an aligned set of signal peptides, let `C(a, p)` be the count of residue `a` at window position `p ∈ {−13,…,−1,+1,+2}`, and let `E(a)` be the residue's background ("Expect") count. The position-specific log-odds weight is [1][3]

```
W(a, p) = ln( C(a, p) / E(a) )
```

with a zero count replaced by a pseudocount before the log: `1.0 × 10⁻¹⁰` at the conserved columns −3 and −1 (forcing a strong penalty when the conserved small residue is absent), and `1.0` at all other columns [3]. The `1.0 × 10⁻¹⁰` is von Heijne's 1987 modification, used by `sigcleave` [3]; the 1986 paper uses `1/N` at these two columns, with `N` the number of aligned sequences (161 or 36) [6]. The score of a candidate cleavage site whose +1 residue is sequence index `i` is the sum over the window [3]:

```
S(i) = Σ_{p = −13}^{+2} W( seq(i+p'), p )      (p' maps window position p to sequence offset)
```

The predicted cleavage site is `argmax_i S(i)`; cleavage occurs between the −1 and +1 residues, so the mature protein begins at index `i` [2][3].

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `S(i)` is the sum of log-odds weights over 15 window columns | matches `sigcleave.c` scoring loop [3] |
| INV-02 | Returned site is the argmax of `S(i)` over the search range | `maxweight`/`maxsite` update [3] |
| INV-03 | Cleavage is between mature-start−1 and mature-start (1-based) | EMBOSS `+1`/`−1` convention [2][3] |
| INV-04 | Output is case-independent | input is upper-cased before scoring |
| INV-05 | `IsLikelySignalPeptide ⇔ S ≥ minWeight` (default 3.5) | threshold of BioPerl's `Sigcleave` [8]; `sigcleave.c` uses `>`, which differs only at exact equality |
| INV-06 | `14 ≤ CleavagePosition ≤ n` | a site is scored only when positions −13..−1 all exist |

### 2.5 Comparison with Related Methods (Optional)

| Aspect | von Heijne weight matrix (this) | Hydrophobicity scan (Kyte-Doolittle) |
|--------|--------------------------------|--------------------------------------|
| Output | single cleavage position + score | hydrophobic regions |
| Basis | position-specific residue frequencies [1] | average hydropathy [—] |
| Use | signal-peptide cleavage prediction | transmembrane / hydrophobic core |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `proteinSequence` | `string` | required | Amino-acid sequence, one-letter codes | case-insensitive; ≥ 15 residues for a result |
| `prokaryote` | `bool` | `false` | Use the prokaryotic matrix instead of eukaryotic | — |
| `minWeight` | `double` | `3.5` | Acceptance threshold for the likelihood flag | EMBOSS recommends ≥ 3.5 [2] |
| `options` | `SignalPeptideScanOptions` | `sigcleave` defaults | Overload and hit list; see below | not `null` in `PredictSignalPeptide` |

`SignalPeptideScanOptions`:

| Field | Default | `VonHeijne1986` | Description |
|-------|---------|-----------------|-------------|
| `Prokaryote` | `false` | `false` | Matrix |
| `MinWeight` | `3.5` | `3.5` | Threshold; `ProkaryoticMinWeight` = 7.5 is the value PSORT uses with the prokaryotic matrix [7] |
| `SearchLength` | whole chain | `40` | Last 1-based position that may be the first mature residue; ≥ 1 |
| `OriginalZeroCounts` | `false` | `true` | Zero count at −3/−1: `1e-10` (1987) or `1/N` (1986) |
| `TruncatedWindows` | `false` | `false` | Also score sites with fewer than 13 upstream residues, exactly as `sigcleave` 6.6.0 does; only to reproduce its report (§5.4 #2) |

### 3.2 Output / Return Value

`PredictSignalPeptide` returns `SignalPeptide?`: `null` when no site can be scored, otherwise the fields below. `FindSignalPeptideCleavageSites` returns every site with `Score ≥ MinWeight`, best first (the `sigcleave` report).

| Field | Type | Description |
|-------|------|-------------|
| `CleavagePosition` | `int` | 1-based first residue of the mature protein (cleavage between `CleavagePosition−1` and `CleavagePosition`) |
| `Score` | `double` | von Heijne weight-matrix score at the best site |
| `SignalSequence` | `string` | residues `1..CleavagePosition−1` (the predicted signal peptide) |
| `WindowSequence` | `string` | the scoring window (positions −13..+2); 14 residues when the site is the last residue, fewer for a site that only `TruncatedWindows` admits |
| `IsLikelySignalPeptide` | `bool` | `Score ≥ minWeight` |

### 3.3 Preconditions and Validation

Null, empty, or sequences shorter than one full 15-residue window return `null` (an empty hit list), as does a search range that ends before position 14; with `TruncatedWindows` every non-empty sequence is scored. A search length below 1 throws `ArgumentOutOfRangeException`. Input is upper-cased (case-insensitive). Indexing is 0-based internally; `CleavagePosition` is reported 1-based. Residues outside the 20 standard one-letter codes are not in the matrix and contribute 0 to the score (no exception), as in BioPerl's `Sigcleave` [8]; `sigcleave` itself rejects sequences with B, Z, U, X or *. The accepted alphabet is protein (no DNA/RNA translation).

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate input; reject sequences shorter than 15 residues.
2. Select the eukaryotic (default) or prokaryotic log-odds weight matrix (built once from the count matrices).
3. For each candidate index `i` from 13 to the end of the search range, sum the window weights `W(residue, column)`, skipping unmapped residues and a +2 position past the C-terminus.
4. Take the maximum score (first site on a tie), or keep all sites at or above the threshold.
5. Report per site: 1-based mature start, score, signal sequence, window, and the `Score ≥ minWeight` flag.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

The eukaryotic count matrix (161 signal peptides) and prokaryotic count matrix (36 signal peptides) are reproduced verbatim from EMBOSS 6.6.0 `data/Esig.euk` and `data/Esig.pro` [4], each attributed to von Heijne (1986) [1]. The log-odds transform (with the −3/−1 pseudocount special case) is applied once at static initialization. The default acceptance threshold is 3.5 [2].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `PredictSignalPeptide` | O(n × 15) = O(n) | O(n) | n = sequence length; window is fixed-width |
| Matrix build (once) | O(20 × 15) | O(20 × 15) | static, amortized |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ProteinMotifFinder.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs)

- `ProteinMotifFinder.PredictSignalPeptide(string, bool, double)`: scores all positions and returns the argmax site.
- `ProteinMotifFinder.PredictSignalPeptide(string, SignalPeptideScanOptions)`: the same with explicit options.
- `ProteinMotifFinder.FindSignalPeptideCleavageSites(string, SignalPeptideScanOptions?)`: all accepted sites, best first.
- `ProteinMotifFinder.BuildWeightMatrix(int[][], double[], double)`: builds the log-odds matrix from counts with EMBOSS pseudocounts (private).

### 5.2 Current Behavior

The two count matrices and their background ("Expect") vectors are stored as static literals copied from the EMBOSS data files; the log-odds matrices are computed once. Scoring uses a fixed 15-column window (`pval = −13`, 15 columns) as in `sigcleave.c`. Search/matching reuse: **not applicable** — this is a fixed-width position-specific weight-matrix scan, not substring/occurrence matching, so the repository suffix tree does not apply.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- The eukaryotic (161) and prokaryotic (36) von Heijne (1986) count matrices [1][4].
- The `ln(count/expect)` log-odds transform with the `1.0e-10` penalty at columns −3/−1 and `1.0` elsewhere [3].
- Window positions −13..+2, the argmax single-site selection and the list of all sites above the threshold [3].
- The original 1986 procedure: first 40 positions, `1/N` for zero counts at −3/−1 [6].
- The `-minweight` default of 3.5 as the likelihood threshold [2].

**Not implemented:**

- Later trained predictors. SignalP 6.0 (protein language model + CRF) is licensed under CC BY-NC-ND 2.0, i.e. no commercial use and no derivative works [9], and DTU gives the package with the model weights to academic users only [10]. Its parameters can therefore neither be bundled nor ported here; **users should rely on:** the DTU server.
- GCG `SPScan` (McGeoch pre-filter plus this kind of matrix, recalculated from SignalP data) was part of a discontinued commercial package.

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Min length = 15 | Assumption | very short inputs return null | accepted | one scoring window |
| 2 | Sites with fewer than 13 upstream residues are not scored | Deviation from `sigcleave` | Among 741 human signal peptides and 488 cytosolic proteins, `sigcleave` puts its best site there for 6 and 27 | accepted | For such sites `sigcleave.c` starts the column index at 0, so residue 1 is scored as position −13 whatever the site is (`LLLAADEKR…` gets 5.635 for a 3-residue signal peptide). When the best site has a complete window it drops these windows from the list (`if(isite+pval<0) continue`); when the best site is itself such a window, it lists those after it. `TruncatedWindows = true` reproduces all of this, including the `float` sums, which decide between equal sites of short sequences: the complete report of the binary is the same for 87,572 sequences (2,892 proteins and their first 1–30 residues), both matrices, `-minweight` 0 and 3.5. One difference is common to all modes: a score equal to the threshold is accepted here, `sigcleave` wants more |
| 3 | "First 40 positions" is read as mature start ≤ 40 | Assumption | A signal peptide of 40 or more residues is missed (17 of the 741 human ones) | accepted | [6] does not say whether −1 or +1 is counted; `SearchLength` is adjustable |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Null / empty | `null` | precondition |
| < 15 residues | `null` | one full window required (not with `TruncatedWindows`) |
| Exactly 15 residues | non-null; mature starts 14 and 15 are scored | INV-06 |
| Mature start would be ≤ 13 | never reported, unless `TruncatedWindows` is set | INV-06, §5.4 #2 |
| Lower-case input | identical to upper-case | input upper-cased |
| Non-standard residue (X, B, Z, *) | contributes 0; no exception | not in matrix [8] |
| `minWeight` above the best score | best site returned, `IsLikelySignalPeptide = false` | flag is independent of selection [2] |

### 6.2 Limitations

The method is a statistical heuristic; it always returns a best site even for proteins without a signal peptide (the `IsLikelySignalPeptide` flag, not the presence of a result, indicates a probable signal peptide).

The published figures (≈95 % sensitivity and specificity at 3.5, 75–80 % correct sites [2]) refer to the maximum over the **first 40 positions** [6] and to the data of 1986. Measured with `tools/review/oracles/B14/signal_peptide_sigcleave_oracle.py accuracy` on UniProtKB (2026-12) proteins with an experimentally determined signal peptide (741 human, 133 *E. coli* K-12) and 488 cytosolic human proteins without signal peptide or transmembrane segment:

| Matrix, threshold | Range | Signal peptides accepted | Cytosolic proteins accepted | Correct site |
|---|---|---|---|---|
| Eukaryotic, 3.5 | first 40 | 95.4 % | 5.9 % | 59 % |
| Eukaryotic, 3.5 | whole chain (default) | 98.4 % | 55.3 % | 56 % |
| Prokaryotic, 3.5 | first 40 | 99.2 % | 26.0 % | 82 % |
| Prokaryotic, 7.5 | first 40 | 92.5 % | 4.7 % | 82 % |
| Prokaryotic, 3.5 | whole chain | 100 % | 91.4 % | 81 % |

The negatives of the prokaryotic rows are human proteins, so those rates are indicative only.

 It does not model the n/h/c region lengths explicitly, signal anchors, or lipoprotein cleavage. The matrices are organism-class generic (eukaryote vs prokaryote), not species-specific.

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

**API usage example:**

```csharp
var sp = ProteinMotifFinder.PredictSignalPeptide(achDromeSequence);
// sp.Value.CleavagePosition == 42   (mature protein starts at residue 42)
// sp.Value.Score          ≈ 13.739  (von Heijne weight)
// sp.Value.IsLikelySignalPeptide == true
```

**Yes/no question:**

```csharp
var sp = ProteinMotifFinder.PredictSignalPeptide(seq, SignalPeptideScanOptions.VonHeijne1986);
bool hasSignalPeptide = sp?.IsLikelySignalPeptide ?? false;
```

**Numerical walk-through:** For UniProt P17644 (ACH2_DROME), the maximum weight-matrix score over all positions is 13.739 at mature-protein start residue 42; the 15-residue window ending at position −1 is `…LLVLLLLCETVQA`, matching the EMBOSS `sigcleave` reference output [2]. The runner-up site (mature start 39) scores 12.135, confirming the argmax.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ProteinMotifFinder_PredictSignalPeptide_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ProteinMotifFinder_PredictSignalPeptide_Tests.cs) — covers `INV-01`..`INV-06`
- Evidence: [PROTMOTIF-SP-001-Evidence.md](../../../docs/Evidence/PROTMOTIF-SP-001-Evidence.md)
- Related algorithms: [Domain_Prediction](../ProteinMotif/Domain_Prediction.md)

## 8. References

1. von Heijne, G. 1986. A new method for predicting signal sequence cleavage sites. Nucleic Acids Research 14(11):4683–4690. https://doi.org/10.1093/nar/14.11.4683
2. Rice, P., Longden, I., Bleasby, A. 2000. EMBOSS `sigcleave` application documentation (6.6.0). https://emboss.sourceforge.net/apps/release/6.6/emboss/apps/sigcleave.html
3. EMBOSS 6.6.0 source, `emboss/sigcleave.c` (scoring loop and `sigcleave_readSig` matrix transform). https://raw.githubusercontent.com/lauringlab/CodonShuffle/master/lib/EMBOSS-6.6.0/emboss/sigcleave.c
4. EMBOSS 6.6.0 data files `data/Esig.euk` (161 eukaryotic) and `data/Esig.pro` (36 prokaryotic). https://raw.githubusercontent.com/lauringlab/CodonShuffle/master/lib/EMBOSS-6.6.0/emboss/data/Esig.euk
5. UniProt Consortium. ACH2_DROME (P17644). https://rest.uniprot.org/uniprotkb/P17644.fasta
6. Nielsen, H. 1999. From sequence to sorting: prediction of signal peptides. PhD thesis, Stockholm University, section 4.2.1 (description of von Heijne 1986b: window, zero counts, first 40 positions, test results). https://services.healthtech.dtu.dk/services/SignalP-5.0/PhDthesis.pdf
7. PSORT Users' Manual ("GvH" = weight-matrix score − 7.5 for prokaryotes, − 3.5 for eukaryotes). https://psort.hgc.jp/helpwww2.html
8. BioPerl `Bio::Tools::Sigcleave`. https://raw.githubusercontent.com/bioperl/bioperl-live/master/lib/Bio/Tools/Sigcleave.pm
9. SignalP 6.0 repository, `LICENSE` (CC BY-NC-ND 2.0). https://raw.githubusercontent.com/fteufel/signalp-6.0/main/LICENSE
10. SignalP 6.0 service page. https://services.healthtech.dtu.dk/services/SignalP-6.0/
