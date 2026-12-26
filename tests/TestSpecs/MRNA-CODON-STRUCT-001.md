# Test Specification: MRNA-CODON-STRUCT-001

**Test Unit ID:** MRNA-CODON-STRUCT-001
**Area:** MolTools (mRNA construct design)
**Algorithm:** Joint codon and secondary-structure optimisation of a coding sequence (LinearDesign class, Zhang et al. 2023): lattice (DFA) of all synonymous codings of a protein, Zuker-style dangle-free Turner-2004 MFE folded over that lattice (lattice parsing), CAI weighted by lambda; objective `MFE - lambda * sum ln w(codon)`; exact search and optional beam pruning
**Status:** ☐ In Progress (phases U1-U3: sources, oracle, spec; no code yet)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

---

## 1. Evidence Summary

Evidence file: `docs/Evidence/MRNA-CODON-STRUCT-001-Evidence.md` (cited as `Ev-<topic>`; `D1..D4` = its hand computations).
Oracle: `tools/review/oracles/B32/mrna_codon_struct_oracle.py` -> `TestData/MrnaCodonStruct/mrna_codon_struct_oracle.jsonl.gz` (130 rows), loaded through `Helpers/OracleData`; the `EmbeddedResource` line is already in `Seqeron.Genomics.Tests.csproj`. **Which oracle:** the original LinearDesign program, built from its published sources and run (not committed: licence), **and** an exact brute-force joint optimum computed with ViennaRNA 2.8.0 (`dangles = 0`) over every synonymous coding of 10 tiny proteins; the two agree in 100/100 cases. Row schema (all numbers are plain JSON numbers; sequences are RNA):

- `meta`: `tool`, `vienna`, `energyModel`, `sha256` map, `lambdaUnits`, `codonTables` (per table: Kazusa species id and URL, the entry's own header line, access date, page and CSV sha256, authority rank), `codonTableNote`.
- `table` (x2): `name` (`human`, `yeast`), `source`, `entry`, `codons[] = {codon, aa, freq, w, perThousand, count}` (64 rows, stop codons under `aa = "*"`). The tables are the **Kazusa Codon Usage Database** entries species=9606 and species=4932, not the tables of the LinearDesign archive (owner decision 2026-12-25; Ev "Codon-frequency tables"); their fractions equal `CodonOptimizer.Human` / `CodonOptimizer.Yeast`.
- `readme` (x4): `protein`, `lambda`, `table`, `printed {sequence, structure, mfe, cai}` (the README's own output, produced with the archive's table) + `printedNote`, `printedSequenceCai`, `printedSequenceObjective`, `tool` (the same case rerun under the Kazusa table), `toolMatchesPrintedSequence`, `toolObjective`, `vienna_d0_mfe`, `vienna_d0_structure`, `vienna_d0_structure_equal`, `vienna_d2_mfe`, `cai_independent`.
- `brute` (x100): `protein`, `lambda`, `table`, `codings`, `bruteObjective`, `bruteArgmin[]` (at most 8), `bruteArgminCount`, `bruteBestMfe` (min MFE over all codings), `tool {sequence, structure, mfe, cai}`, `toolObjective`, boolean flags (`toolIsOptimal`, ...).
- `design` (x4): insulin P01308 (110 aa) and GFP P42212 (238 aa) x lambda {0, 4}, human table: `proteinSequence`, `tool`, `vienna_d0_mfe`, `vienna_d2_mfe`, `toolObjective`, `maxCaiCoding`, `maxCai_d0_mfe`, `maxCaiObjective`, `random300_d0_mfe_min`, `caiIndependent`.
- `published` (x16): `id`, `sequence` (CDS, RNA), `sha256`, `publishedMfe`, `publishedCai`, `table {mfe, cai, gc, u}` (null for BNT), `vienna_d0_mfe`, `caiHumanTable` (Kazusa 9606), `caiPublishedDelta` (+0.002 ... +0.012: the published CAI used the archive's table), `caiNote`, `gcPercent`, `uPercent`, `vienna_d2_mfe` (A, gE-A, BNT only), `supplementarySha256`, `sequencesCarriedOver`.
- `count` (x3): `protein`, `length`, `log10Codings`.

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Zhang et al. 2023, Nature 621:396 (full text, Methods, eq. 1-7) | 1 | https://doi.org/10.1038/s41586-023-06127-z | 2026-12-23 |
| 2 | Zhang et al. 2023, Supplementary Information (pseudocode Fig. 2-4, Fig. 9, Tables 2-3, sequences) | 1 | https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06127-z/MediaObjects/41586_2023_6127_MOESM1_ESM.pdf | 2026-12-23 |
| 3 | LinearDesign source and examples (GitHub; Zenodo archive) | 3 | https://github.com/LinearDesignSoftware/LinearDesign ; https://doi.org/10.5281/zenodo.7839739 | 2026-12-23 |
| 4 | Huang et al. 2019 LinearFold, Bioinformatics 35:i295 (beam pruning) | 1 | https://doi.org/10.1093/bioinformatics/btz375 | 2026-12-23 |
| 5 | ViennaRNA 2.0 paper and `model.h` (dangles semantics); ViennaRNA 2.8.0 (oracle) | 1 / 3 | https://doi.org/10.1186/1748-7188-6-26 | 2026-12-23 |
| 6 | Sharp & Li 1987 (CAI, abstract) | 1 | https://doi.org/10.1093/nar/15.3.1281 | 2026-12-23 |
| 7 | Mauger et al. 2019 PNAS (structured CDS, abstract; motivation only) | 1 | https://doi.org/10.1073/pnas.1908052116 | 2026-12-23 |
| 8 | Kazusa Codon Usage Database, entries species=9606 and species=4932 (the oracle's codon-frequency tables); Nakamura, Gojobori & Ikemura 2000, NAR 28:292 | 2 (paper 1) | https://www.kazusa.or.jp/codon/ ; https://doi.org/10.1093/nar/28.1.292 | 2026-12-25 |

### 1.2 Key Evidence Points

1. The design objective is **additive over codons**: `MFECAI_lambda(r) = MFE(r) - lambda * sum_i ln w(codon_i)`, `w(c) = f(c) / max_synonymous f` — Ev-Zhang#1 (eq. 5/6), Ev-Supp#1.
2. The design space is a DFA with at most two states per position; lattice parsing finds the optimal sequence and structure together in `O(|G||D|^3)`, quadratic in practice — Ev-Zhang#2,#3.
3. The energy model is Turner 2004 **without dangling ends** (= ViennaRNA `dangles = 0`) — Ev-Zhang#5; confirmed by 100 brute-force cases, 4 README examples, 2 medium designs and 15/16 published MFEs (Ev-Oracle).
4. The released program is exact; beam search (top-b per step; b = 500 gives 1.2% energy gap on the spike) is described in the paper and pseudocode only — Ev-Zhang#6, Ev-Supp#2, Ev-Impl#6.
5. CAI in the tool is the geometric mean over **all** codons (Met, Trp and the stop included) — Ev-Impl#3, D2, 100/100 brute rows.
6. The paper's counts and the README / Supplementary examples are the published reference values (2.4 x 10^632 codings; README examples; Supp. Tables 2-3) — Ev-Zhang#7, Ev-Impl#9, Ev-Supp#4.
7. `CodonOptimizer.ReduceSecondaryStructure` **reduces** structure; it is not a stability baseline. The paper's baseline is conventional codon optimisation (max-CAI) — Ev-Repo, Ev-Zhang#8.

### 1.3 Documented Corner Cases

- lambda = 0 (MFE-only), large lambda (max-CAI), lambda < 0 (rare codons favoured; Extended Data Fig. 4); ties at the optimum (2-48 tied codings in the oracle); stop codon only if `*` is given; invalid residue rejected; table must have 64 codons; Met/Trp have `ln w = 0`; Leu/Ser/Arg are the non-product codon families — Ev-Corner#1-#7.
- The paper's side constraints (5' leader of 15 nt unpaired; no helix of 33 or more bp) are not part of the core objective and are absent from the released code — Ev-Corner#9.

### 1.4 Known Failure Modes / Pitfalls

1. Using default d2 energies (RNAfold default, repo `CalculateMinimumFreeEnergy`) in place of d0: the numbers differ (spike design a: -2393.2 d2 vs -2287.3 d0) and the optimum itself changes.
2. Reporting the objective instead of the MFE, or the CAI over a different set of codons (Sharp-Li/CodonW exclude Met/Trp/stop), makes README values irreproducible.
3. Comparing designs by sequence when the optimum is tied: only the objective is defined.
4. Treating `ReduceSecondaryStructure` as the stability baseline (it works in the opposite direction on 40-nt windows).
5. Memory: the exact search keeps O(n^2) items; the reference program exceeded the memory of the oracle machine on the 1,273-aa spike (Ev-Oracle). A large exact design needs a guard or the beam.

### 1.5 BLOCKED / not implemented parts (declared)

- **33-bp helix limit** of the paper's "Additional design constraints": the method is not described and not in the code (Ev A-BLOCKED). Not implemented; `LIMITATIONS.md` proposal at U5.
- **Beam b = 500 / 1.2% gap on the spike** and the **exact spike design** (10.7 min on a 377 GB machine): not reproducible in this environment (unreachable memory/time); hand-off item, not required for correctness.
- **Alternative genetic codes, modified nucleotides, adjacent-codon and restriction-site constraints** (paper "Expressiveness"): described only qualitatively (Supp. Fig. 5, Extended Data Fig. 3), no oracle values; not in the first version (A7).

---

## 2. Canonical Methods Under Test (proposed API, file `MolTools/MrnaCodonStructure.cs`, `public static class MrnaCodonStructure`, namespace `Seqeron.Genomics.MolTools`)

All XML summaries state "research-grade, alpha, not for clinical or diagnostic use" and cite Zhang 2023 (and Supp. Fig. 3-4). Proteins are one-letter, case-insensitive, 20 amino acids and optionally a trailing `*`; sequences are RNA (A/C/G/U), 0-based coordinates; energies in kcal/mol rounded to 0.01.

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `JointDesignResult Design(string protein, CodonUsageTable table, double lambda = 0.0, int? beamSize = null, CancellationToken cancellationToken = default)`; `sealed record JointDesignResult(string Protein, string Sequence, string Structure, double Mfe, double Cai, double SumLogAdaptiveness, double Objective, double Lambda, int? BeamSize)` | MrnaCodonStructure | Canonical | exact lattice parsing (`beamSize = null`) or beam-pruned (A1); `Mfe` = energy of `Structure` under the dangle-free model; `Objective = Mfe - Lambda * SumLogAdaptiveness`; `Cai = exp(SumLogAdaptiveness / codons)` over all codons (A5) |
| `double CalculateMfeNoDangles(string rna)` | MrnaCodonStructure | Canonical | Turner 2004 MFE with no dangling ends/terminal-mismatch contributions of multiloops and the exterior loop (ViennaRNA `dangles = 0`), composed from the public `RnaSecondaryStructure` energy primitives (A2); also the independent check of `Design` |
| `double CalculateObjective(string codingSequence, CodonUsageTable table, double lambda)` | MrnaCodonStructure | Canonical | `CalculateMfeNoDangles(cds) - lambda * CalculateSumLogAdaptiveness(cds, table)` |
| `double CalculateSumLogAdaptiveness(string codingSequence, CodonUsageTable table)`; `double CalculateCai(string codingSequence, CodonUsageTable table)` | MrnaCodonStructure | Canonical | `sum ln w` and `exp(sum/n)`, `w = f / max f` per synonymous family incl. stop (A5, A7); reuse of `CodonUsageAnalyzer.CalculateCai` only where its conventions agree (decided at U5 via DUP_MAP; the stop codon must be scored) |
| `double CountSynonymousCodingsLog10(string protein)` | MrnaCodonStructure | Canonical | `sum log10(degeneracy)` under the standard genetic code (D1) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `Objective = Mfe - Lambda * SumLogAdaptiveness` and equals `CalculateObjective(Sequence, table, Lambda)` (exact designs) | Yes | Ev-Zhang#1 eq. 5; D2-D4 |
| INV-2 | **Exactness:** for `beamSize = null`, `Objective <=` the objective of every synonymous coding of the protein, i.e. equals the brute-force minimum | Yes | oracle `brute` 100/100; Ev-Zhang#3 |
| INV-3 | The sequence translates (standard code) to the protein; length `3|p|`; a stop codon is present iff `*` is the last residue | Yes | Ev-Impl#1 (`FINAL_CHECK`) |
| INV-4 | `Structure` is a balanced dot-bracket string of length `n`, every pair is A-U, G-C or G-U with at least 3 unpaired nt in every hairpin; no pseudoknots | Yes | Ev-Zhang#3 (CKY grammar) |
| INV-5 | For an exact design, `Mfe = CalculateMfeNoDangles(Sequence)` (the joint optimum folds to its own MFE) and `Mfe <= 0` | Yes | INV-2; oracle `vienna_d0_*` |
| INV-6 | `lambda = 0` -> `Mfe` equals the minimum MFE over all codings (`bruteBestMfe`) | Yes | Ev-Zhang#1; oracle `brute` |
| INV-7 | **Parametric monotonicity (D5):** for exact designs with `0 <= l1 < l2`: `SumLogAdaptiveness(l1) <= SumLogAdaptiveness(l2)` and `Mfe(l1) <= Mfe(l2)` | Yes | derived below (D5) |
| INV-8 | `0 < Cai <= 1`; `Cai = 1` iff every codon is the most frequent of its family; Met/Trp (w = 1) contribute `ln w = 0` | Yes | Ev-Zhang eq. 3; Ev-Impl#3 |
| INV-9 | `CountSynonymousCodingsLog10 = sum log10 deg(aa)`; MNDTEAI = log10 384; spike (+stop) = 632.373 | Yes | D1; oracle `count` |
| INV-10 | **Beam:** `Objective(beam b) >= Objective(exact)`; the beam result is a valid coding of the protein; `Mfe(beam) >= CalculateMfeNoDangles(Sequence)`; equal to the exact design when `b` is at least the number of live items | Yes (the equality threshold is A1) | Ev-Supp#3 (search error >= 0), Ev-LinearFold |
| INV-11 | Results are unchanged by the case of the protein; deterministic (same input -> same output) | Yes | Ev-Impl#1 (upper-casing) |
| INV-12 | Tie policy: when several codings share the optimum, `Sequence` is one of them; only `Objective`/`Mfe`/`Cai`-independent facts are asserted unless the optimum is unique | Yes | Ev-Corner#2; oracle `bruteArgminCount` |
| INV-13 | `d2 <= d0` energy of the same sequence (dangles only stabilise): the ViennaRNA 2.8.0 default-model MFE (oracle `vienna_d2_mfe`) `<= CalculateMfeNoDangles(s) + 0.05` (U8: the repository's `RnaSecondaryStructure.CalculateMinimumFreeEnergy` keeps NNDB-precision parameters and is not asserted equal to ViennaRNA d2: B12 residual, QUEUE.md R20) | Yes | oracle rows (-1.4 <= -1.1, ...); ViennaRNA `model.h` |

**D5 (parametric monotonicity, hand proof).** Let `x_1, x_2` be exact optima for `l1 < l2`, `M = MFE`, `L = sum ln w`, objective `M - lambda L`. Optimality gives `M1 - l1 L1 <= M2 - l1 L2` and `M2 - l2 L2 <= M1 - l2 L1`. Adding: `(l2 - l1)(L1 - L2) <= 0`, so `L1 <= L2`. From the first inequality `M1 - M2 <= l1 (L1 - L2) <= 0` when `l1 >= 0`, so `M1 <= M2`. (For `l1 < 0` only the `L` statement holds; INV-7 is therefore tested on `lambda >= 0`.)

---

## 4. Test Cases

Oracle rows are addressed by `kind` and fields as in section 1. Tolerances: MFE compared after rounding to 0.01 (energies are sums of 0.01 steps), `Within(0.05)` for the 1.9-3.8 kb published MFEs (published values have one decimal); objective `Within(1e-4)` (the tool stores codon weights as floats); CAI to 3 decimals (as printed).

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Relative adaptiveness | `w` from the human table for GCG, GAU, ACG, AAA, AAG, UAA, UAG, UGA, AUG, UGG; and all 64 `w` of both tables equal the oracle `table.w` | GCG 0.275, GAU 0.85185, ACG 0.30556, AAA 0.75439, AAG 1, UAA 0.63830, UAG 0.51064, UGA 1, AUG 1, UGG 1 | D2, D3; Ev-Zhang#1 eq. 3; oracle `table` |
| M14 | Table provenance | all 64 fractions and amino acids of `table.human` / `table.yeast` equal `CodonOptimizer.Human` / `CodonOptimizer.Yeast` (same two Kazusa entries) | exact | Ev "Codon-frequency tables"; oracle `table`, `meta.codonTables` |
| M2 | CAI and `sum ln w` | `CalculateSumLogAdaptiveness` of AUGAACGAUACGGAGGCGAUC (human) = -2.63695 and `CalculateCai` = 0.686; the four designs of the `readme` rows give CAI 0.686, 0.918, 0.945 (stop codon scored), 0.677 | exact to 3 decimals | D2; oracle `readme.cai_independent` and `readme.tool.cai` |
| M3 | Dangle-free MFE, README | `CalculateMfeNoDangles` of the four designs of the `readme` rows | -1.1, -6.0, -15.8, -1.1 (and not the d2 values -1.4, -6.7, -16.0, -1.1); for the three designs equal to the sequence printed in the README also the printed value | Ev-Impl#9; oracle `readme.tool.mfe`, `vienna_d0_mfe`, `vienna_d2_mfe` |
| M4 | Dangle-free MFE, published designs | `CalculateMfeNoDangles` of the 16 `published` sequences | equals `publishedMfe` within 0.05 for 15 sequences; gE-C: equals the oracle ViennaRNA 2.8.0 value -928.0 (published -932.3: the documented divergence is asserted, not hidden); mismatch is a defect of the energy composition (A2) | Ev-Supp#4; oracle `published` |
| M5 | Brute-force optimum | for each of the 100 `brute` rows: `Design(protein, table(name), lambda)`: `Objective` within 1e-4 of `bruteObjective`; translates to the protein; `Mfe == CalculateMfeNoDangles(Sequence)`; `Sequence` in `bruteArgmin` when `bruteArgminCount <= 8`, equal to `bruteArgmin[0]` when the count is 1 | pass for all 100 | Ev-Zhang#1,#3; oracle `brute` (tool and ViennaRNA agree 100/100) |
| M6 | MFE-only design | `lambda = 0` rows: `Mfe == bruteBestMfe` | pass | INV-6; oracle `brute` |
| M7 | Tool reproduction | the four README proteins rerun under the Kazusa tables: `Design` objective equals `readme.toolObjective` and is not worse than `readme.printedSequenceObjective` (the README's coding is a valid coding); for MPNTLACP/lambda 3 (unique optimum) the sequence is AUGCCAAACACCCUGGCAUGCCCC with structure `((((((.......)))))).....`, `Mfe = -6.0`, CAI 0.918 | pass | oracle `readme`, `brute` |
| M8 | Hand cases (structure-free) | `MK` human: lambda 1 -> `AUGAAG`; lambda -1 -> `AUGAAA` with CAI 0.851; lambda 0 -> `AUGAAG` or `AUGAAA` (objective 0); `MK*` lambda 1 -> `AUGAAGUGA`; `Mfe = 0` and `Structure = "......"`; objective(AAA) = +0.32277 lambda | exact | D3; Ev-Impl (tool confirmation) |
| M9 | Parametric monotonicity | the 20 protein x table groups of `brute` over lambda {0, 0.3, 1, 3, 10}: `Design` outputs satisfy INV-7 | pass | D5 (derived); oracle `brute` |
| M10 | Round trip and structure validity | every design of M5/M11: INV-3 and INV-4 (balanced, canonical pairs, hairpin loop >= 3) | pass | Ev-Impl#1; Ev-Zhang#3 |
| M11 | Medium protein (insulin) | insulin P01308 (110 aa, the `design` rows): lambda 0 -> `Mfe = -247.3`, CAI 0.734; lambda 4 -> `Mfe = -200.7`, CAI 0.966, `Objective = -185.6369` | within the tolerances above; sequence not compared (ties) | oracle `design` (tool = ViennaRNA d0 structure) |
| M12 | Count of codings | `CountSynonymousCodingsLog10`: MNDTEAI = log10(384) = 2.58433; the spike protein (translation of the `published` CDS, 1,273 aa) + `*` = 632.3730 (= 2.36 x 10^632, the paper's 2.4 x 10^632); without stop 631.8959 | within 1e-3 | D1; Ev-Zhang#7; oracle `count` |
| M13 | Input contract | `null` protein/table -> `ArgumentNullException`; empty protein, a character outside the 20 amino acids and `*` (`X`, `B`, `Z`, `U`, digit, space, and the non-ASCII look-alikes U+017F / U+0131 that invariant upper-casing would fold to `S` / `I`: U8 defect F1), an internal `*`, a table without exactly 64 codons -> `ArgumentException`; `NaN` or -infinity lambda -> `ArgumentOutOfRangeException`; lower case accepted and equal to upper case | as listed | Ev-Corner#4,#5; Ev-Impl#1; A3, A4, A9 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Beats the baselines | insulin, human table, lambda 0: `Mfe <=` the dangle-free MFE of (a) the max-CAI coding (oracle -138.7), (b) the best of 300 random codings (oracle -123.8), (c) the output of `CodonOptimizer.ReduceSecondaryStructure` and of `OptimizeSequence(MaximizeCAI)` applied to the back-translated coding, all scored with `CalculateMfeNoDangles`; and `Mfe <= 1.4 x` the max-CAI MFE (oracle ratio 1.78; paper "1.8 times" on spike/gE, GFP 1.94) | pass | exactness theorem (INV-2) + oracle `design`; (c) states honestly that `ReduceSecondaryStructure` works in the opposite direction |
| S2 | GFP (238 aa) | lambda 0 -> -429.4 (CAI 0.753); lambda 4 -> -374.2 (CAI 0.922), `Objective = -297.1293` | within tolerance | oracle `design`; time budget measured at U4 (O(n^3)), moved to the heavy tier only if > 60 s |
| S3 | Beam invariants | `beamSize` = 1, 2, 5, 50, 500 on 6 `brute` proteins and on insulin: INV-10 (objective >= exact, valid coding, Mfe >= MFE of its sequence); for b >= 1000 on the tiny proteins the objective equals the exact one | pass | A1; Ev-Supp#3, Ev-LinearFold |
| S4 | Tie handling | rows with `bruteArgminCount > 1`: the sequence is in the argmin set (count <= 8) and the objective equals the oracle's | pass | INV-12 |
| S5 | Table dependence at a unique optimum | MNDTEAI, lambda 0.3 (unique optima): human -> `AUGAACGAUACGGAGGCGAUC`, CAI 0.686; yeast -> `AUGAAUGAUACGGAAGCGAUC`, CAI 0.677; both `Mfe = -1.1`; at lambda 3 yeast -> `AUGAAUGAUACUGAAGCUAUU`, human -> `AUGAACGACACCGAGGCCAUC` | exact | oracle `brute` (qualitative: Fig. 3, Extended Data Fig. 4b); lambda 0 is tied (4 optima), so not asserted by sequence |
| S6 | Stop codon design | `MHCRLAGK*` (6 optimal codings at lambda 0): the design ends in UAA, UAG or UGA, the stop is scored (CAI of lambda 1 yeast design 0.682 with UAA) | exact | oracle `brute`; Ev-Impl#3 |
| S7 | Delegation and consistency | `Design(...).Objective == CalculateObjective(result.Sequence, ...)`; `Cai == CalculateCai(...)`; `SumLogAdaptiveness` equals the sum of M1 weights | equal | internal consistency (INV-1) |
| S8 | Determinism and cancellation | two runs identical; a cancelled token throws `OperationCanceledException` | pass | INV-11; repo convention (`CalculateMinimumFreeEnergy`) |
| S9 | Published CAI/GC/U | `CalculateCai` of the 16 published sequences equals `publishedCai` (3 decimals); the sequence translates to the spike (a-h, BNT) / gE protein | pass | Ev-Supp#4; oracle `published` |
| S10 | Design translation of a published protein | translate spike design a, run `CountSynonymousCodingsLog10`, and assert `CalculateObjective(a, human, 0) == publishedMfe` | within 0.05 | Ev-Supp#4 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | d0 vs d2 | INV-13 on the four designs of the `readme` rows using the oracle's ViennaRNA d2 values (U8: not the repo's `CalculateMinimumFreeEnergy`, whose parity with ViennaRNA d2 is a B12 property) | d2 <= d0 and the pairs differ by 0.3, 0.7, 0.2, 0.0 | oracle `vienna_d2_mfe` |
| C2 | lambda = +infinity (A4) | result is a max-CAI coding with the best MFE among max-CAI codings (each codon is one of the most frequent codons of its family; the sequence itself only where every family's maximum is unique - Kazusa human Arg ties AGA = AGG = 0.21); CAI = 1 for tiny proteins | pass | A4; oracle `table` |
| C3 | Negative lambda | lambda = -1 on `brute`-type proteins: objective equals the brute-force value recomputed from the table (hand-checked for `MK`) | pass | D3, Extended Data Fig. 4 |
| C4 | 5' leader option (A6) | optional `leaderUnpaired` parameter: the first 15 nt have the maximal number of unpaired positions among the leader enumerations | pass | Ev-Zhang#10 (A6) |
| C5 | Spike-scale (hand-off) | exact or beam design of the 1,273-aa spike: MFE within the beam error of the paper (1.2% at b = 500) of the published designs | blocked here | Ev-Zhang#6; needs a large-memory machine |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing tests (`MrnaCodonStructure` does not exist). `tests/Seqeron/Seqeron.Genomics.Tests/Seqeron.Genomics.Tests.csproj` already carries `<Compile Remove="...Unit\MolTools\MrnaCodon*.cs...">` (placeholder of the unit): U4 must lift that exclusion for the new files. Sibling files: `Unit/MolTools/MrnaIvtTemplate_*_Tests.cs`; related existing code: `CodonOptimizer.ReduceSecondaryStructure`, `RnaSecondaryStructure` primitives.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M13, S1-S10, C1-C5 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical files:** `MrnaCodonStructure_Design_Tests.cs` (M5-M11, S1-S6, S8, C2-C4), `MrnaCodonStructure_CalculateMfeNoDangles_Tests.cs` (M3-M4, C1), `MrnaCodonStructure_CalculateCai_Tests.cs` (M1-M2, S7, S9-S10), `MrnaCodonStructure_CountSynonymousCodingsLog10_Tests.cs` (M12), `MrnaCodonStructure_InputContract_Tests.cs` (M13), plus `MrnaCodonStructure_OracleRows.cs` (loader of the corpus and `CodonUsageTable` builder from `table` rows). **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `MrnaCodonStructure_Design_Tests.cs` | Canonical | filled in U4 |
| `MrnaCodonStructure_CalculateMfeNoDangles_Tests.cs` | Canonical | filled in U4 |
| `MrnaCodonStructure_CalculateCai_Tests.cs` | Canonical | filled in U4 |
| `MrnaCodonStructure_CountSynonymousCodingsLog10_Tests.cs` | Canonical | filled in U4 |
| `MrnaCodonStructure_InputContract_Tests.cs` | Canonical | filled in U4 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1-28 | M1-M13, S1-S10, C1-C5 | ❌ Missing | to be implemented in U4 | pending |

**Total items:** 28
**✅ Done:** 0 | **⛔ Blocked:** 1 (C5, hand-off) | **Remaining:** 27 (filled in U4/U5)

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| (after U5) | | |

---

## 6. Assumption Register

**Total assumptions:** 9 (A1-A9; the 33-bp rule is BLOCKED, not assumed)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Beam rule: per step j keep the top b of the `P` and `S` items by prefix-plus-item score (Supp. Fig. 3-4); default exact; the equality threshold and tie-breaking are the unit's | INV-10, S3 |
| A2 | The dangle-free energy composed from the public `RnaSecondaryStructure` primitives equals ViennaRNA `dangles = 0` (to be demonstrated by M3/M4; the oracle decides) | M3, M4, M5, INV-5 |
| A3 | An internal `*` is rejected (the tool accepts it) | M13 |
| A4 | lambda = +infinity accepted as lexicographic optimum; NaN / -infinity rejected | M13, C2 |
| A5 | Result CAI follows the tool's convention (all codons incl. Met/Trp/stop) | M2, INV-8, S9 |
| A6 | Optional 5' leader enumeration (first 15 nt) and its tie-breaking/refold model | C4 |
| A7 | Standard genetic code and the table's own stop family only; other genetic codes, modified nucleotides, adjacent-codon and restriction-site constraints are not in the first version | scope, 1.5 |
| A8 | ~~The two CSV tables are the tool's own and are not asserted equal to `CodonOptimizer.Human` / `Yeast`~~ **RESOLVED 2026-12-25**: the tables are the Kazusa entries species=9606 / 4932 with recorded provenance and ARE asserted equal to the presets (M14) | M1, M5, M14 |
| A9 | An empty protein is an `ArgumentException` (no source defines it; the tool prints nothing) | M13 |

---

## 7. Open Questions / Decisions

1. **Licence and patent (owner decision, blocks nothing technical):** the LinearDesign algorithm has a patent filing (README) and the code licence is "free for academic, non-profit, and research use ... can be licensed for commercial use ... redistribution of the code ... not permitted" (Zenodo `license.txt`). The C# unit is a clean-room implementation from the paper and the Supplementary pseudocode (no source translated, no source or binary committed; the committed corpus holds numeric outputs and the CC BY 4.0 published sequences; the archive's own codon tables were removed on 2026-12-25 by the owner's decision and replaced by the Kazusa entries). The owner should confirm that a research-grade implementation in this library is acceptable and whether a commercial-use notice belongs in the XML docs / `LIMITATIONS.md`.
2. **Memory guard for the exact search:** the reference program was killed by the kernel (memory) on the 1,273-aa spike here. U5 measures the C# memory per `n` and decides whether the exact search throws a `LimitationPolicy`-style error above a measured length, or switches to the beam by default; either way the choice is recorded in `LIMITATIONS.md`.
3. **Which published sequences run in the fast tier:** the seven 1.9-kb gE rows and the BNT/spike rows cost one dangle-free fold each; U4 measures the time and keeps all 16 in the normal tier if each fold is under about 30 s, else the 3.8-kb spike rows go to the heavy tier (never skipped).
4. **Cross-batch request (to confirm at U5 against DUP_MAP):** a public relative-adaptiveness helper in `CodonUsageAnalyzer` (the private `RelativeAdaptiveness`) would remove the need for the unit's own `w` computation; it is a small additive change to a finished batch (rule "Requests to a FINISHED batch").

---

## 8. Change History

- **2026-12-23 (U1-U3)**: initial TestSpec.
- **2026-12-25 (audit round 1, owner decision "replace the codon tables")**: the oracle's two codon-frequency tables are no longer the ones shipped inside the LinearDesign archive (no stated provenance there; the archive forbids redistribution) but the **Kazusa Codon Usage Database** entries species=9606 (human) and species=4932 (yeast), fetched by the oracle script itself with their provenance recorded in `meta.codonTables`; the whole corpus was regenerated with the reference tool run under them (`-c` option). Rows updated here: the `meta` / `table` / `readme` / `published` schemas (section 1), source 8, M1 (ACG 0.30556, AAA 0.75439, UAA 0.63830, UAG 0.51064), M2 (-2.63695 / 0.686; 0.686, 0.918, 0.945, 0.677), M3 (-15.8 instead of -13.5 for the third design, d2 -16.0, C1 difference 0.2), C2 (the Arg tie of the Kazusa human table makes the lambda = +infinity coding unique only up to that tie), M7 (CAI 0.918; the objective is compared with `readme.toolObjective` and bounded by `readme.printedSequenceObjective` instead of being equal to the objective of the README's printed coding, which is the optimum of the archive's table, not of this one), S1 (max-CAI baseline -138.7, ratio 1.78), S5 (CAI 0.686 / 0.677), S9 (the published CAI column was computed with the archive's table and is now reproduced to 0.012, so the test asserts the oracle's `caiHumanTable` exactly and `caiPublishedDelta` as the measured difference). **New row M14** (table provenance: all 64 fractions equal the `CodonOptimizer.Human` / `Yeast` presets, which cite the same two Kazusa entries). **A8 resolved.** Unchanged: every published MFE / GC% / U% and the codings counts (table-independent facts), and the tool's exactness (100/100 brute-force cases, now 78 unique and 22 tied optima instead of 82/18).
