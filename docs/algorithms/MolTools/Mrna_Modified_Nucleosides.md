# mRNA Modified Nucleosides (Pseudouridine Thermodynamics)

| Field | Value |
|-------|-------|
| Algorithm Group | MolTools / mRNA construct design |
| Test Unit ID | MRNA-MODNUC-001 |
| Related Projects | Seqeron.Genomics.MolTools, Seqeron.Mcp.MolTools |
| Implementation Status | Reference for pseudouridine (Psi); representation only for m1Psi, m5C, 5moU |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

Therapeutic mRNA replaces uridine by pseudouridine (Psi), N1-methylpseudouridine (m1Psi) or 5-methoxyuridine (5moU), and cytidine by 5-methylcytidine (m5C), fully or in a fraction of the positions. This unit (a) represents such a construct (positions, parent bases, ViennaRNA one-letter text) and (b) quantifies the effect of Psi-A pairs on base-pairing free energy by substituting the Hudson 2013 Table 3 nearest-neighbour values on top of the repository's Turner 2004 energy. Thermodynamics exist only for Psi at 37 C; the other nucleosides are refused, never approximated.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Full substitution means that one nucleotide is replaced at every position (Kariko 2008 [4]); m1Psi may be combined with m5C (Andries 2015 [6]); partial substitution is a fraction (25/50/100 %) of the uridines (Miles 2026 [7]). A Psi stabilises RNA duplexes in a sequence-context dependent way (Kierzek 2014 [3]); Hudson, Bloomingdale and Znosko (2013) derived eight Psi-A stacking parameters and a terminal Psi-A term [1].

### 2.2 Core Model

Duplex (Eq. 5 of [1]): dG37 = 4.09 + sum of nearest-neighbour stacks + end penalties, with Psi-A doublets from Table 3 (`AP/UA` -2.80, `CP/GA` -2.77, `GP/CA` -3.29, `UP/AA` -1.62, `PA/AU` -2.10, `PC/AG` -2.49, `PG/AC` -2.20, `PU/AA` -2.74 kcal/mol), Watson-Crick doublets from Turner 2004 / Xia 1998, 0.31 for a terminal Psi-A pair and 0.45 for a terminal U-A pair.

Structure: `Unmodified` = `RnaSecondaryStructure.CalculateFreeEnergy` (Psi read as U); `Delta` = sum over stacks containing a Psi-A pair next to a Watson-Crick pair of (Table 3 value - Turner value of the same doublet with Psi as U) + (0.31 - 0.45) per helix end facing a loop (exterior loop, multiloop, hairpin, interior loop other than 1x1, bulge > 1) closed by a Psi-A pair; a single-nucleotide bulge counts as the stack of its two pairs (Turner bulge-1 rule); `Modified = Unmodified + Delta`. This is the replacement ViennaRNA 2.8.0 performs [8].

### 2.3 Modeling Assumptions

A1 un-parameterised Psi contexts (two adjacent Psi-A pairs, Psi.G wobble, Psi-A beside G.U) keep the Turner value and are counted; A2 partial substitution = round-half-away(f x N) positions by a seeded partial Fisher-Yates shuffle (the sources fix only the fractions); A3 (revised by the independent check U8) the terminal correction is applied at every helix end the ViennaRNA 2.8.0 engine charges it at, hairpin and interior-loop closing pairs included (1x1 interior loops, single-nucleotide bulges and stacks excluded), because the reference implementation does so and the repository Turner model carries the AU end term at those loops too; A4 310.15 K only; A5 0-based positions; A6 DNA T read as U, case-insensitive; A7 m1Psi, m5C, 5moU thermodynamics refused.

### 2.4 Properties and Invariants

Substitution returns exactly the parent-base positions in increasing order (full) or round-half-away(f x N) distinct ones; `Delta <= 0` for every structure (all eight Table 3 ddG and the terminal ddG are negative); `Modified = Unmodified + Delta`; a list without a Psi-A pair next to a Watson-Crick pair gives `Delta = 0`; a doublet read from either strand gives the same parameter; Table 3 satisfies dG = dH - 310.15 dS/1000 within 0.03.

## 3. Contract

### 3.1 Inputs and Parameters

| Method | Input |
|--------|-------|
| `Substitute(rna, nucleoside, fraction = 1.0, seed = 0)` | RNA (T read as U), nucleoside, fraction in [0, 1] |
| `ValidateModifications(rna, mods)` | modifications (0-based position, nucleoside) |
| `ToModifiedString` / `ParseModifiedString` | ViennaRNA codes P = Psi, 1 = m1Psi, ? = m5C |
| `PredictDuplexFreeEnergy(top, mods)` | top strand 5'-3', perfect complement |
| `CalculateFreeEnergy(rna, dotBracket, mods, temperature = 310.15)` | pseudoknot-free dot-bracket |
| `EvaluateMfeStructure(rna, mods)` | structure = repository MFE of the unmodified sequence |

### 3.2 Output / Return Value

`ModifiedFreeEnergy(Unmodified, Delta, Modified, ReplacedStacks, ReplacedTerminals, UnparameterisedStacks)` in kcal/mol; `EvaluateMfeStructure` returns an upper bound of the true modified MFE (no per-position hook exists in the Turner code, which is not edited).

### 3.3 Preconditions and Validation

`ArgumentNullException` for null arguments; `ArgumentOutOfRangeException` for a position outside the sequence, a fraction outside [0, 1] or a temperature other than 310.15 K; `ArgumentException` for a parent-base mismatch (Psi at a non-U, m5C at a non-C) or a duplicate position; `NotSupportedException` (message names the missing source) for any thermodynamic request involving m1Psi, m5C or 5moU, including a mixed list.

## 4. Algorithm

### 4.1 High-Level Steps

1. Normalise (upper case, T to U), validate the modification list, refuse non-Psi thermodynamics.
2. Evaluate the unmodified structure with `RnaSecondaryStructure.CalculateFreeEnergy`.
3. Walk the dot-bracket: for every stacked pair doublet with a Psi pair look up Table 3 (either strand); replaced stacks add the difference to the Turner value, others are counted as un-parameterised.
4. For every helix end facing a loop (not a stack or a single-nucleotide bulge) closed by Psi-A add 0.31 - 0.45; a single-nucleotide bulge is processed like a stack (step 3).

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

Parameter tables: `MrnaModifiedNucleosideParameters.PseudouridineStackEnergies` (keys `XY/X'Y'`, `P` = Psi) and `PseudouridineTerminalPenalty` (0.31), values of Hudson 2013 Table 3 (`MrnaModifiedNucleosideParameters.cs`, not in `Turner2004Parameters.cs`).

### 4.3 Complexity

Linear in the sequence length (plus the Turner evaluation / MFE of `RnaSecondaryStructure`).

## 5. Implementation Notes

### 5.1 Location and Entry Points

`src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaModifiedNucleosides.cs`, `MrnaModifiedNucleosideParameters.cs`; MCP tools `mrna_modified_substitute`, `mrna_modified_free_energy`, `mrna_modified_duplex_free_energy`.

### 5.2 Current Behavior

Reproduces the 24 published predicted duplex dG37 values of Hudson 2013 Table 1 within 0.011 and the ViennaRNA 2.8.0 modified-base engine on 33 structure rows within the stack-rounding tolerance.

### 5.3 Conformance to Theory / Spec

| Item | Source | Status |
|------|--------|--------|
| Table 3 values and terminal 0.31 | Hudson 2013 [1] | exact |
| Duplex prediction (Eq. 5) | [1] Table 1 | within 0.011 for all 24 duplexes |
| Stack substitution on a structure | ViennaRNA 2.8.0 `sc_cb_mod.c` [8] | equal within the stack-rounding tolerance (67 structure rows, 8 MFE rows) |

### 5.4 Deviations and Assumptions

Hairpin / interior-loop closing Psi-A pairs: first implemented without the terminal term (A3 of the first version, Evidence F2); the independent check U8 found that the repository Turner model charges the AU end term there (interior loops, bulges > 1, triloops) and that ViennaRNA 2.8.0 replaces it by 0.31, so the unit now follows the engine (finding F-MODNUC-1; also F-MODNUC-2: single-nucleotide bulge stacks). ViennaRNA `eval_structure` omits the modified exterior-stem terminal term while its MFE charges it (Evidence F1); the oracle uses the constrained-MFE path.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

Empty list: `Delta = 0`. Psi in an unpaired loop: no change. Two adjacent Psi-A pairs: unchanged and counted. Fraction 0 / 1 are independent of the seed.

### 6.2 Limitations

m1Psi (Dutta 2024; Kierzek 2026 preprint), m5C (Hopfinger 2020, computational only) and 5moU have no opened experimental nearest-neighbour set; the primary tables could not be reached. Psi.G, Psi.U, Psi.C pairs are not parameterised. 37 C only. The modified MFE is not folded (energy of the unmodified MFE structure only).

## 7. Examples and Related Material

### 7.1 Worked Example

`CGAUACG` with Psi at 3: -2.36 - 2.35 - 2.80 - 2.10 - 2.24 - 2.36 + 4.09 = -10.12 kcal/mol (Hudson Table 1 predicted -10.12). Hairpin `GCAUACGGAAACGUAUGC`, `(((((((....)))))))`, Psi at 3: `Delta` = -2.47 (two stacks replaced).

### 7.3 Related Tests, Evidence, or Documents

- Evidence: `docs/Evidence/MRNA-MODNUC-001-Evidence.md`; TestSpec: `tests/TestSpecs/MRNA-MODNUC-001.md`
- Tests: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaModifiedNucleosides_*_Tests.cs`; MCP: `tests/Seqeron/Seqeron.Mcp.MolTools.Tests/MrnaModifiedNucleosidesToolsTests.cs`
- Oracle: `tools/review/oracles/B32/mrna_modnuc_oracle.py`

### 7.4 Change History

- 2026-12-23: Implementation, docs and MCP tools (B32, U5-U7).

## 8. References

1. Hudson GA, Bloomingdale RJ, Znosko BM (2013). Thermodynamic contribution and nearest-neighbor parameters of pseudouridine-adenosine base pairs in oligoribonucleotides. RNA 19:1474-1482. https://doi.org/10.1261/rna.039610.113
2. Hopfinger MC, Kirkpatrick CC, Znosko BM (2020). Predictions and analyses of RNA nearest neighbor parameters for modified nucleotides. NAR 48:8901. https://doi.org/10.1093/nar/gkaa654
3. Kierzek E et al. (2014). The contribution of pseudouridine to stabilities and structure of RNAs. NAR 42:3492. https://doi.org/10.1093/nar/gkt1330
4. Kariko K et al. (2008). Mol Ther 16:1833. https://doi.org/10.1038/mt.2008.200
5. Kariko K et al. (2005). Immunity 23:165. https://doi.org/10.1016/j.immuni.2005.06.008
6. Andries O et al. (2015). J Control Release 217:337. https://doi.org/10.1016/j.jconrel.2015.08.051
7. Miles JR et al. (2026). Mol Ther Nucleic Acids. https://doi.org/10.1016/j.omtn.2026.103058
8. ViennaRNA 2.8.0 (modified-base soft constraints). https://pypi.org/project/ViennaRNA/2.8.0/
