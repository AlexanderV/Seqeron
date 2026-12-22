# seqeron-rna-structure — tool map (all 29)

Server: **analysis**. One backing class: `RnaSecondaryStructure.*`.
This skill is **not** in `domain-map.json`, so it has **no** generated `_generated/tools.md` —
**this curated map is the index.** Verify schemas in `docs/mcp/tools/analysis/<tool>.md`.

> Coordinates: base-pair indices are **0-based** positions into the sequence; dot-bracket indices
> are `(openingIndex, closingIndex)`. Energies are **kcal/mol** (37 °C by default; most tools accept `temperature` in Kelvin), Turner 2004
> nearest-neighbour parameters. `minimum_free_energy` returns **0** when no structure forms.
> Always confirm exact I/O in the tool doc.

## Fold / predict structure

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `predict_rna_structure` | `RnaSecondaryStructure.PredictStructure` | Stem-loop-candidate prediction (exterior loop of selected hairpin stem-loops; no multiloops/interior loops, so not the global optimum) → sequence, dot-bracket, base pairs, stem-loops, pseudoknots, total MFE. | `predict_rna_structure.md` |
| `minimum_free_energy` | `RnaSecondaryStructure.CalculateMinimumFreeEnergy` | Zuker-style O(n³) DP MFE (Turner 2004), kcal/mol; 0 if no structure. `minLoopSize` default 3 (values < 3 clamped). | `minimum_free_energy.md` |
| `rna_mfe_structure` | `RnaSecondaryStructure.CalculateMfeStructure` | Minimum-free-energy structure (Zuker DP, Turner 2004, ViennaRNA RNAfold d2 counterpart) → dot-bracket, base pairs, MFE; `temperature` supported. | `rna_mfe_structure.md` |
| `rna_pseudoknot_structure` | `RnaSecondaryStructure.PredictStructurePseudoknotRecursive` | pknotsRG csr-PK fold (single or nested knots, `allowNestedKnots`; relaxed helices by default) → dot-bracket with knot families, energy. | `rna_pseudoknot_structure.md` |
| `rna_structure_energy` | `RnaSecondaryStructure.CalculateFreeEnergy` | Free energy of a given sequence + dot-bracket structure (Turner 2004 d2 evaluator); `temperature` supported. | `rna_structure_energy.md` |
| `rna_structure_probability` | `RnaSecondaryStructure.CalculateStructureProbability` | Boltzmann probability `exp((G_ensemble − E_S)/RT)` of one structure; take E_S from `rna_structure_energy`, G_ensemble from `rna_partition_function`. | `rna_structure_probability.md` |
| `rna_window_mfe` | `RnaSecondaryStructure.CalculateWindowMfe` | MFE (kcal/mol) of every window (start, length) of a sequence in one pass; capped by `maxWindows` (`truncated`). Each value equals `rna_mfe_structure` of that window. | `rna_window_mfe.md` |
| `rna_loop_energy` | `RnaSecondaryStructure.CalculateLoopEnergy` | Energy of the single hairpin (p = q = -1) / stack / bulge / interior loop closed by pair (i, j) with inner pair (p, q); same term as the MFE evaluator. | `rna_loop_energy.md` |

## Ensemble / accessibility (McCaskill)

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `rna_partition_function` | `RnaSecondaryStructure.CalculatePartitionFunction` | Ensemble free energy, base-pair and unpaired probabilities, centroid, MFE probability, diversity; `temperature`. | `rna_partition_function.md` |
| `rna_region_accessibility` | `RnaSecondaryStructure.CalculateRegionUnpairedProbability` | P(region entirely unpaired) in the whole-sequence ensemble and the opening energy −RT ln P. | `rna_region_accessibility.md` |
| `rna_windowed_accessibility` | `RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities` | RNAplfold-style local accessibility for every position and u = 1..maxU (window W, span L). | `rna_windowed_accessibility.md` |

## Stem-loops / complementary arms

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_stem_loops` | `RnaSecondaryStructure.FindStemLoops` | Enumerate hairpin candidates: stem bounds/pairs/energy, loop type/bounds/size/seq, dot-bracket, Turner total energy. G-U allowed when `allowWobble`. | `find_stem_loops.md` |
| `find_rna_inverted_repeats` | `RnaSecondaryStructure.FindInvertedRepeats` | Antiparallel complementary arms (left arm reverse-complements right arm) across a `minSpacing..maxSpacing` loop → potential stems. **RNA** complement rules (distinct from DNA `find_inverted_repeats`). | `find_rna_inverted_repeats.md` |

## Pseudoknots

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `pseudoknot_orders` | `RnaSecondaryStructure.AssignPseudoknotOrders` | Nesting order (layer) of each pair; additive `minimumLayers` / `minimumLayerAssignment` = exact minimum layer count. | `pseudoknot_orders.md` |
| `detect_pseudoknots` | `RnaSecondaryStructure.DetectPseudoknots` | Crossing base pairs: for ordered pairs `(i,j)`/`(k,l)`, a pseudoknot iff `i<k<j<l`; nested/disjoint excluded. Each crossing pair-of-pairs reported once. Input pairs carry `type` WatsonCrick/Wobble/NonCanonical. | `detect_pseudoknots.md` |

## Base pairing

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `can_pair` | `RnaSecondaryStructure.CanPair` | `true` for A-U, G-C, or G-U wobble (case-insensitive), else `false`. | `can_pair.md` |
| `base_pair_type` | `RnaSecondaryStructure.GetBasePairType` | Classify a pair → `WatsonCrick` (A-U, G-C) / `Wobble` (G-U) / `null` if it cannot pair. | `base_pair_type.md` |
| `rna_complement_base` | `RnaSecondaryStructure.GetComplement` | RNA complement of one base: A↔U, G↔C (IUPAC ambiguity mapped; T→A). | `rna_complement_base.md` |
| `generate_random_rna` | `RnaSecondaryStructure.GenerateRandomRna` | Random A/C/G/U test sequence of a given length and GC fraction in [0,1]; deterministic with `seed`. | `generate_random_rna.md` |

## Dot-bracket notation

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `validate_dot_bracket` | `RnaSecondaryStructure.ValidateDotBracket` | Every bracket balanced + family-matched (`()[]{}<>` + letter pairs); `(]` rejected. | `validate_dot_bracket.md` |
| `parse_dot_bracket` | `RnaSecondaryStructure.ParseDotBracket` | Parse into `(openingIndex, closingIndex)` tuples, one stack per bracket family; unpaired `.,-:_~` skipped; `strict: true` rejects unbalanced input (`())`, `(]`). | `parse_dot_bracket.md` |
| `rna_to_dot_bracket` | `RnaSecondaryStructure.ToDotBracket` | Base pairs + length → dot-bracket(-letter) string (ViennaRNA `db_from_ptable` families); inverse of `parse_dot_bracket`. | `rna_to_dot_bracket.md` |

## Free-energy terms (Turner 2004, kcal/mol at 37 °C)

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `stem_energy` | `RnaSecondaryStructure.CalculateStemEnergy` | Nearest-neighbour stacking over consecutive pairs + AU/GU terminal penalties. Single-pair stem = 0. | `stem_energy.md` |
| `hairpin_loop_energy` | `RnaSecondaryStructure.CalculateHairpinLoopEnergy` | Size initiation + terminal mismatch; tri/tetra/hexaloop bonuses, all-C penalty, G-U closure adj. 3-nt loop = initiation only. | `hairpin_loop_energy.md` |
| `internal_loop_energy` | `RnaSecondaryStructure.CalculateInternalLoopEnergy` | `int11` lookup when `n1=n2=1`; else size init + asymmetry + terminal mismatches. | `internal_loop_energy.md` |
| `bulge_loop_energy` | `RnaSecondaryStructure.CalculateBulgeLoopEnergy` | n=1: init + stacking + special-C bonus − RT·ln(states); n>1: size init. | `bulge_loop_energy.md` |
| `multibranch_loop_energy` | `RnaSecondaryStructure.CalculateMultibranchLoopEnergy` | Affine `a + b·unpaired + c·helices` (a=9.25, b=0.91, c=−0.63) + optional stacking + strain +3.14. | `multibranch_loop_energy.md` |
| `dangling_end_energy` | `RnaSecondaryStructure.GetDanglingEndEnergy` | 5'/3' dangling-end stacking (NNDB) keyed `closing5+dangling+closing3`; `is3Prime` selects table; 0 if absent. | `dangling_end_energy.md` |
| `terminal_mismatch_energy` | `RnaSecondaryStructure.GetTerminalMismatchEnergy` | Terminal-mismatch stacking for closing pair + first mismatch (NNDB). Used by hairpin/internal/coaxial. | `terminal_mismatch_energy.md` |
| `flush_coaxial_stacking` | `RnaSecondaryStructure.CalculateFlushCoaxialStacking` | Coaxial stacking energy for two flush RNA helices (NNDB Turner 2004). | `flush_coaxial_stacking.md` |
| `mismatch_coaxial_stacking` | `RnaSecondaryStructure.CalculateMismatchCoaxialStacking` | Mismatch-mediated coaxial stacking energy (NNDB Turner 2004). | `mismatch_coaxial_stacking.md` |

## Envelope

- **RNA-STRUCT-001** — documented-only limitation (no runtime guard). Tertiary-stabilised knots are
  not recoverable as the MFE by any NN model; non-csr-PK pseudoknots (kissing / loop-loop /
  triple-crossing) are not faithfully detectable. See
  [`docs/Validation/LIMITATIONS.md`](../../../../docs/Validation/LIMITATIONS.md) and the STOP rule in
  [`../SKILL.md`](../SKILL.md).

## Not a tool here (route elsewhere)

- **Pre-miRNA hairpins, miRNA seed/target pairing, RNA-seq, splicing:** → [`bio-annotation`](../../bio-annotation/SKILL.md).
