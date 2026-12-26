# mRNA Codon and Secondary-Structure Joint Design (LinearDesign class)

| Field | Value |
|-------|-------|
| Algorithm Group | MolTools / mRNA construct design |
| Test Unit ID | MRNA-CODON-STRUCT-001 |
| Related Projects | Seqeron.Genomics.MolTools, Seqeron.Mcp.MolTools |
| Implementation Status | Simplified |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

`MrnaCodonStructure` chooses the codons of a protein-coding mRNA sequence and predicts its secondary structure in one step. All synonymous codings of a protein form a small automaton (a lattice with at most two states per nucleotide boundary); Zuker-style minimum-free-energy (MFE) folding is run over that lattice ("lattice parsing"), so the sequence and its structure are optimised jointly for the objective `MFE - lambda * sum ln w(codon)` (Zhang et al. 2023, eq. 5). With `lambda = 0` the result is the most stable coding, with a large `lambda` it approaches the codon-optimised (maximum-CAI) coding. The search is exact by default and can be pruned with a beam. The energy model is Turner 2004 **without dangling ends** (ViennaRNA `dangles = 0`), as in the paper. Only the coding region is designed (no UTRs, cap, tail or modified nucleotides).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

mRNA stability (in-solution half-life) correlates with the structuredness of the coding sequence, while translation efficiency correlates with codon optimality (Mauger et al. 2019, abstract; motivation only). Because there are about 10^632 synonymous codings of the SARS-CoV-2 spike, exhaustive search is impossible; LinearDesign (Zhang et al. 2023) shows that the whole set is a regular language (a deterministic finite automaton) and that folding over this automaton is a context-free-grammar-by-DFA intersection solvable in `O(|G||D|^3)` time, quadratic in practice (Zhang et al. 2023, main text and Methods "Lattice parsing"; Bar-Hillel intersection).

### 2.2 Core Model

- Relative adaptiveness `w(c) = f(c) / max_{c' synonymous to c} f(c')`, the synonymous families being those of the standard genetic code, the stop codons forming one family (Zhang et al. 2023, eq. 3).
- `CAI = exp((1/n) * sum_i ln w(c_i))` over **all** n codons including Met, Trp and the stop codon (the convention of the reference program and of eq. 3; Sharp & Li 1987 / CodonW exclude them).
- Objective `MFECAI_lambda(r) = MFE(r) - lambda * sum_i ln w(c_i)` (Zhang et al. 2023, eq. 5-6); additive over codons, so the codon cost is attached to one lattice edge per codon.
- MFE: Turner 2004 nearest-neighbour model, stack, bulge, interior and hairpin loops, multiloop `a + b*unpaired + c*branches` with `a = 9.3`, `b = 0`, `c = -0.9`, terminal AU/GU penalty 0.5 per helix end, **no dangling ends and no terminal mismatches in the exterior and multiloops** (ViennaRNA `dangles = 0`; Zhang et al. 2023 Methods: dangling ends do not contribute in LinearDesign; Lorenz et al. 2011 and `model.h`).
- Beam search (Huang et al. 2019; Zhang et al. 2023 Supplementary Fig. 3-4): at every right end `j` only the `b` items with the lowest (prefix score + item score) are kept.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Zero-frequency codons are not defined by any source; every codon frequency must be positive and finite (A8 / table contract) | A table with a zero is rejected with `ArgumentException` instead of being given an invented floor |
| ASM-02 | The beam rule (top `b` per right end by prefix-plus-item score; ties by lowest index) is the unit's reading of Supp. Fig. 3-4 (TestSpec A1) | A beam result is only guaranteed to be a valid coding with objective >= exact; its exact value depends on this reading |
| ASM-03 | The 5' leader option (first 15 nt unpaired as far as possible) is the unit's reading of the paper's "Additional design constraints" (a): design the rest, enumerate every coding of the first 5 codons, refold each, keep the most unpaired leader, ties by lowest objective then ordinal sequence (TestSpec A6) | Different tie-breaking would pick another leader among equals |
| ASM-04 | `lambda = +infinity` means "restrict every codon to the most frequent synonymous codon(s), then minimise the MFE among those" (TestSpec A4); the reported `Objective` is then `Mfe` | A finite very large lambda gives the same coding when lambda exceeds the energy gap divided by the smallest non-zero `|ln w|` |
| ASM-05 | Standard genetic code only; the table's stop codons form their own family (TestSpec A7) | Alternative genetic codes are not designed |
| ASM-06 | Tie policy: at `lambda = 0` many codings share the minimum MFE; the design uses an internal weight of 1e-6 (total effect below one energy step of 0.01 kcal/mol), i.e. among the most stable codings it reports the most codon-optimal one (the lambda -> 0+ limit); the reported `Objective` is exact. The reference program's own choice among ties differs (oracle `design`, lambda 0: insulin CAI 0.739, GFP 0.757 for the tool's tied optimum) | The CAI at lambda 0 is not comparable one-to-one with the tool's tied optimum; objective and MFE are |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `Objective = Mfe - Lambda * SumLogAdaptiveness`, equal to `CalculateObjective(Sequence, table, Lambda)` for exact designs | eq. 5; the traceback structure is the MFE structure of its own sequence |
| INV-02 | Exactness: with `BeamSize = null` the objective equals the minimum over all synonymous codings (100/100 brute-force oracle rows) | the lattice recursion enumerates every path with its best structure |
| INV-03 | The sequence translates to the protein, has length `3 |protein|`, a stop codon iff `*` is last | lattice construction |
| INV-04 | `Structure` is a balanced, pseudoknot-free dot-bracket string; pairs are A-U, G-C or G-U with at least 3 unpaired nt in every hairpin | CKY grammar of the fold |
| INV-05 | `Mfe = CalculateMfeNoDangles(Sequence)` and `Mfe <= 0` | INV-02 |
| INV-06 | `lambda = 0` gives the minimum MFE over all codings | objective = MFE |
| INV-07 | Parametric monotonicity for `0 <= l1 < l2`: `SumLog(l1) <= SumLog(l2)` and `Mfe(l1) <= Mfe(l2)` | exchange argument of the two optimality inequalities |
| INV-08 | `0 < Cai <= 1`, `Cai = 1` iff every codon is the most frequent of its family | `w <= 1` |
| INV-09 | `CountSynonymousCodingsLog10 = sum log10 deg(residue)` (spike + stop = 632.373) | product of the degeneracies |
| INV-10 | Beam: objective >= exact objective, valid coding, `Mfe(beam) >= MFE of its sequence`, equal to exact for a beam at least the number of live items | pruning only removes candidates |
| INV-11 | Case-insensitive protein, deterministic output | normalisation; ordered tie-breaks |
| INV-13 | `d2 <= d0`: the ViennaRNA default (dangles = 2) MFE of a sequence is not above its dangle-free MFE (the repository's `RnaSecondaryStructure.CalculateMinimumFreeEnergy` keeps NNDB-precision parameters and deviates from ViennaRNA d2 by up to 0.14 on the README sequences; not asserted) | dangles only stabilise (ViennaRNA `model.h`) |

### 2.5 Comparison with Related Methods

| Aspect | This unit (LinearDesign class) | `CodonOptimizer.ReduceSecondaryStructure` / `OptimizeSequence` |
|--------|-------------------------------|---------------------------------------------------------------|
| Objective | joint `MFE - lambda * sum ln w` over the whole CDS | local rule-based codon rewriting; reduces structure in 40-nt windows |
| Optimality | exact (or beam-bounded) | heuristic |
| Energy | Turner 2004 dangle-free MFE of the whole sequence | window-local scores |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `protein` | string | required | One-letter protein | 20 amino acids, optional trailing `*`, case-insensitive, non-empty, at most 1333 residues (4000 nt) |
| `table` | `CodonOptimizer.CodonUsageTable` | required | Host codon usage | exactly 64 RNA codons, positive finite frequencies |
| `lambda` | double | 0 | weight of the codon term | NaN and -infinity rejected; +infinity = max-CAI restriction (ASM-04) |
| `beamSize` | int? | null | beam size, null = exact | >= 1 |
| `cancellationToken` | CancellationToken | default | cooperative cancellation | observed once per length class (exact) or per right end (beam) |
| `leaderUnpaired` | bool | false | 5' leader step (ASM-03) | refolds every leader coding (up to 6^5 = 7776) |

`CalculateMfeNoDangles(rna)`: RNA (T read as U), at most 6000 nt, empty gives 0. `CalculateObjective`, `CalculateSumLogAdaptiveness`, `CalculateCai` take a coding sequence (length multiple of 3) and a table; `CountSynonymousCodingsLog10(protein)` takes a protein incl. `*`.

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Protein` | string | upper-cased input |
| `Sequence` | string | designed CDS (RNA, 3 x length) |
| `Structure` | string | dot-bracket of `Sequence` (its dangle-free MFE structure) |
| `Mfe` | double | kcal/mol, rounded to 0.01 |
| `Cai` | double | `exp(SumLogAdaptiveness / codons)` over all codons |
| `SumLogAdaptiveness` | double | `sum ln w` |
| `Objective` | double | `Mfe - Lambda * SumLogAdaptiveness` (`Mfe` for lambda = +infinity) |
| `Lambda`, `BeamSize` | double, int? | echo of the parameters |

### 3.3 Preconditions and Validation

`null` protein or default table: `ArgumentNullException`. Empty protein, a character outside the 20 amino acids and `*`, an internal `*`, a table that is not exactly 64 codons with positive finite frequencies, or more than 4000 nt (1333 residues): `ArgumentException`. `lambda` NaN or -infinity, `beamSize <= 0`: `ArgumentOutOfRangeException`. Cancelled token: `OperationCanceledException`. `CountSynonymousCodingsLog10` accepts internal `*` (degeneracy 3).

## 4. Algorithm

### 4.1 High-Level Steps

1. Normalise and validate the protein and the table; compute `ln w` for the 64 codons (family maximum from the standard code).
2. Build the lattice: a node is a codon prefix (at most two per boundary because the synonymous codons of Leu, Ser and Arg split into two prefix groups); an edge is a nucleotide with a weight (`-lambda ln w` on the codon-final edge).
3. Fill the dynamic programme over lattice items: `V(i,j)(a,b)` (i and j paired, lattice edges a, b), `WM(u,v)(qs,qe)` (multiloop segment with at least one branch), `W(k)(q)` (exterior); hairpin, stack/bulge/interior (n1 + n2 <= 30) and multiloop options, path consistency through the automaton states.
4. Exact search fills spans in increasing length (parallel over start positions); beam search fills right ends left to right and prunes `V` and `WM` to the top `b` items per right end.
5. Trace back from `W(n)` to the codon sequence and the pairs; report `Mfe` = DP value minus the chosen codon weights.
6. Optionally apply the 5' leader step (ASM-03) and the `lambda = +infinity` restriction (ASM-04).

`CalculateMfeNoDangles` runs the same recursion on a single path with integer centi-kcal arithmetic.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

Energy terms are read from the repository's public Turner 2004 primitives (`RnaSecondaryStructure.CalculateInternalLoopEnergy`, `LoopEvaluator`, `CalculateMultibranchLoopEnergy`, `Turner2004Parameters`, `Turner2004InteriorLoopTables`) and reconciled with the ViennaRNA 2.8.0 parameter file `rna_turner2004.par` (dangles = 0), the oracle of the unit; where the repository carries NNDB values that ViennaRNA does not, the oracle decides:

| Term | Repository (NNDB) | Used here (ViennaRNA 2.8.0) |
|------|-------------------|------------------------------|
| Stack energies | 0.01 resolution (e.g. -3.26) | rounded to 0.1 (e.g. -3.3) |
| Terminal AU/GU | 0.45 | 0.5 |
| Hairpin first mismatch | terminal mismatch + bonuses + 0.45 | `mismatch_hairpin` table (96 values) |
| Interior G.G and U.U first mismatch (generic and 2x3 loops) | -1.2 / -0.7 (and AU/GU variants) | `mismatch_interior`, `mismatch_interior_23` (26 entries differ) |
| Special G.U hairpin closure, all-C hairpin loop penalty, bulge degeneracy and special-C bonus, GGUC 3-stack | applied | not part of ViennaRNA d0, neutralised |
| Hairpin loops larger than 30 | - | `hairpin[30] + trunc(107.856 ln(m/30))` centi-kcal |

All other terms (stack matrix, bulge and interior initiation, 1x1/1x2/2x2 tables, 1xn mismatches, multiloop 9.3 / -0.9, special tri-, tetra- and hexaloops) are identical in both and are read from the repository tables. Agreement is verified against ViennaRNA 2.8.0 `dangles = 0` on 170 random sequences (10 to 300 nt, exact equality) and on the oracle rows (README 4/4, published 16/16 within 0.05).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `CalculateMfeNoDangles`, n nt | `O(n^3)` multiloop splits (vectorised), `O(n^2 * 30^2)` loops | `3 n^2` ints | at most 6000 nt (432 MB); measured: 1600 nt 2.5 s, 3819 nt (spike design) 16-20 s CPU on the shared 4 cores |
| `Design`, exact, L residues (n = 3L) | `O(|D|^3)` splits, `O(n^2 * 30^2 * 4)` loops | dense `O(n^2)` doubles | at most 4000 nt; measured Release, 4 cores shared with other jobs: insulin 110 aa 3-4 s, GFP 238 aa 6-8 s, 500 aa 44 s, 800 aa 103 s (200 MB), spike-scale 1273 aa 400 s (413 MB peak working set) |
| `Design`, beam b | same per column, fewer live items | dense (no saving) | the beam prunes the search, not the storage |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MrnaCodonStructure.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaCodonStructure.cs)

- `MrnaCodonStructure.Design(...)`: joint design, returns `JointDesignResult`.
- `MrnaCodonStructure.CalculateMfeNoDangles(...)`: dangle-free MFE of a sequence ([MrnaCodonStructure.SequenceFold.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaCodonStructure.SequenceFold.cs)).
- `CalculateObjective`, `CalculateSumLogAdaptiveness`, `CalculateCai`, `CountSynonymousCodingsLog10`.
- Engine: [MrnaCodonStructure.Lattice.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaCodonStructure.Lattice.cs) (automaton), [MrnaCodonStructure.Fold.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaCodonStructure.Fold.cs) (lattice folding, beam, traceback), [MrnaCodonStructure.Energy.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaCodonStructure.Energy.cs) (dense dangle-free energy tables).

### 5.2 Current Behavior

- Clean-room implementation from the paper (main text, Methods, Supplementary pseudocode); the LinearDesign source was not used or translated (research-use licence, no redistribution; the algorithm is the subject of a patent filing of its authors).
- Relative adaptiveness is computed here (`w = f / f_max` per standard-code family, stops as a family, no CodonW 0.01 floor); `CodonUsageAnalyzer`'s adaptiveness is private, excludes stops and applies a floor, so it is not reused.
- The 33-bp helix limit of the paper's "Additional design constraints" is not described in a source that was opened and is not implemented.
- `Design` refuses sequences above 4000 nt (1333 residues): the dense tables are quadratic in memory (measured 413 MB peak at 3819 nt, 200 MB at 2400 nt).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Objective `MFE - lambda * sum ln w`, `w = f / f_max` per family incl. stops, CAI over all codons (eq. 3, 5).
- Exact lattice parsing with a deterministic automaton (<= 2 nodes per boundary) and Zuker-style recursion without dangling ends.
- Beam pruning per right end by prefix plus item score (Supp. Fig. 3-4).
- Number of codings (`2.36 x 10^632` for the spike).

**Intentionally simplified:**

- Dense `O(n^2)` storage for both exact and beam search (the paper's linear-time, sparse beam implementation is not reproduced); **consequence:** the beam gives no memory saving, a design is limited to 4000 nt.
- Beam tie-breaking and the leader step are the unit's readings (ASM-02, ASM-03).

**Not implemented:**

- The 33-bp helix limit; **users should rely on:** no current alternative.
- Alternative genetic codes, adjacent-codon constraints, restriction-site avoidance, modified nucleotides (paper "Expressiveness"); **users should rely on:** `CodonOptimizer` for site removal after design (the design is then no longer jointly optimal).
- The paper's reported spike runtimes/gaps (b = 500, 1.2% energy gap) are not reproduced; the exact spike-scale design runs in about 6-7 minutes and 413 MB (MFE -2486.7 at lambda 0 for the first 1273 codons of the published spike CDS; at lambda 0 the objective does not depend on the codon table).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Energy reconciliation with ViennaRNA 2.8.0 (4.2) | Deviation | the repository's NNDB tables are not used where they differ from the oracle | accepted | TestSpec A2: the oracle decides |
| 2 | Published MFE of gE-C (-932.3) vs ViennaRNA 2.8.0 d0 (-928.0) | Deviation | recorded, not explained (paper used ViennaRNA 2.4.14) | open | the unit asserts -928.0 |
| 3 | Beam rule, leader step, +infinity lambda, tie policy | Assumption | ASM-02, ASM-03, ASM-04, ASM-06 | accepted | |
| 4 | Codon tables of the oracle: the Kazusa Codon Usage Database entries species=9606 / species=4932, not the two tables shipped inside the LinearDesign archive (no stated provenance there; redistribution forbidden) | Deviation from the reference tool's defaults | the CAI values printed in the tool's README and the CAI column of Supp. Tables 2-3 are reproduced only to 0.012; every published MFE, GC% and U% is table-independent and still exact | accepted (owner decision 2026-12-25) | Evidence "Codon-frequency tables"; TestSpec M14, A8 |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Protein `MK`, lambda 0 | `Mfe = 0`, `Structure = "......"` | no pair fits in 6 nt (every 6-mer has MFE 0, ViennaRNA) |
| Stop codon `*` | scored like any codon; internal `*` rejected | A3; the tool prints the stop with the CDS |
| Met / Trp | one codon, `ln w = 0` | w = 1 |
| Tied optima | any one is returned; only objective/Mfe are defined | INV-12 |
| beam 1 | still a valid coding | prune keeps at least the best item |
| lambda negative | favours rare codons | Zhang Extended Data Fig. 4 |

### 6.2 Limitations

- Designs are limited to 4000 nt (1333 residues); the spike-scale design (1273 aa) runs but takes minutes (about 6-7 minutes exact on 4 shared cores); longer inputs need a sparse implementation (see `docs/Validation/LIMITATIONS.md`, MRNA-CODON-STRUCT-001).
- The dense beam saves search work only.
- MFE only (no partition function); a single structure is reported.
- The leader step refolds up to 7776 candidates and can take minutes.

## 7. Examples and Related Material

### 7.1 Worked Example

```csharp
var table = CodonOptimizer.Human;
JointDesignResult d = MrnaCodonStructure.Design("MPNTLACP", table, lambda: 3.0);
// objective = d.Mfe - 3.0 * d.SumLogAdaptiveness; d.Structure is the dangle-free MFE structure of d.Sequence
double mfe = MrnaCodonStructure.CalculateMfeNoDangles(d.Sequence); // equals d.Mfe
```

Reference tool (oracle `readme`, run with the Kazusa species=9606 table, i.e. the fractions of `CodonOptimizer.Human`): protein `MPNTLACP`, lambda 3 gives `AUGCCAAACACCCUGGCAUGCCCC`, structure `((((((.......)))))).....`, MFE -6.0, CAI 0.918. Its README prints CAI 0.910 for the same design because it was produced with the codon table shipped inside its archive, which this repository does not carry (Evidence, "Codon-frequency tables").

### 7.3 Related Tests, Evidence, or Documents

- Tests: [MrnaCodonStructure_Design_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaCodonStructure_Design_Tests.cs), [MrnaCodonStructure_CalculateMfeNoDangles_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaCodonStructure_CalculateMfeNoDangles_Tests.cs), [MrnaCodonStructure_CalculateCai_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaCodonStructure_CalculateCai_Tests.cs), [MrnaCodonStructure_CountSynonymousCodingsLog10_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaCodonStructure_CountSynonymousCodingsLog10_Tests.cs), [MrnaCodonStructure_InputContract_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaCodonStructure_InputContract_Tests.cs) - cover `INV-01` to `INV-13`, `ASM-02` to `ASM-04`, `ASM-06`.
- MCP tools: [mrna_codon_design](../../mcp/tools/moltools/mrna_codon_design.md), [mrna_codon_mfe](../../mcp/tools/moltools/mrna_codon_mfe.md), [mrna_codon_score](../../mcp/tools/moltools/mrna_codon_score.md), [mrna_codon_count_codings](../../mcp/tools/moltools/mrna_codon_count_codings.md).
- Evidence: [MRNA-CODON-STRUCT-001-Evidence.md](../../Evidence/MRNA-CODON-STRUCT-001-Evidence.md)
- Test specification: [MRNA-CODON-STRUCT-001.md](../../../tests/TestSpecs/MRNA-CODON-STRUCT-001.md)
- Related algorithms: [Mrna_Cap_And_PolyA_Tail](Mrna_Cap_And_PolyA_Tail.md)

## 8. References

1. Zhang H, Zhang L, Lin A, et al. 2023. Algorithm for optimized mRNA design improves stability and immunogenicity. Nature 621:396-403. https://doi.org/10.1038/s41586-023-06127-z
2. Zhang H, et al. 2023. Supplementary Information (pseudocode Fig. 2-4, Tables 2-3). https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06127-z/MediaObjects/41586_2023_6127_MOESM1_ESM.pdf
3. Huang L, Zhang H, Deng D, Zhao K, Liu K, Hendrix DA, Mathews DH. 2019. LinearFold: linear-time approximate RNA folding by 5'-to-3' dynamic programming and beam search. Bioinformatics 35:i295-i304. https://doi.org/10.1093/bioinformatics/btz375
4. Lorenz R, et al. 2011. ViennaRNA Package 2.0. Algorithms for Molecular Biology 6:26. https://doi.org/10.1186/1748-7188-6-26
5. Sharp PM, Li WH. 1987. The codon adaptation index. Nucleic Acids Research 15:1281-1295. https://doi.org/10.1093/nar/15.3.1281
6. Mauger DM, et al. 2019. mRNA structure regulates protein expression through changes in functional half-life. PNAS 116:24075-24083. https://doi.org/10.1073/pnas.1908052116
7. Nakamura Y, Gojobori T, Ikemura T. 2000. Codon usage tabulated from international DNA sequence databases: status for the year 2000. Nucleic Acids Research 28:292. https://doi.org/10.1093/nar/28.1.292 ; Kazusa Codon Usage Database https://www.kazusa.or.jp/codon/ - entries species=9606 and species=4932, the codon-frequency tables of this unit's oracle and of the `CodonOptimizer.Human` / `CodonOptimizer.Yeast` presets.
