# Functional Prediction (Homology Transfer + Pathway Enrichment)

| Field | Value |
|-------|-------|
| Algorithm Group | Metagenomics |
| Test Unit ID | META-FUNC-001 |
| Related Projects | Seqeron.Genomics.Metagenomics |
| Implementation Status | Reference-checked (alignment search = blastp with BLAST+ default settings) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Functional prediction assigns biological function to predicted genes/proteins in a metagenome and then asks which biological pathways are statistically over-represented among them. This unit implements: (1) `PredictFunctions` (motif containment) and `PredictFunctionsByAlignment` (protein database search), which transfer an annotation (function, pathway, KO, COG category) to a query protein and reports the homology significance as a BLAST bit score and E-value computed from Karlin-Altschul statistics [1][2][3]; and (2) `FindPathwayEnrichment`, which scores each pathway with the hypergeometric over-representation test [4]. The numerical core (bit score, E-value, hypergeometric p-value) is exact with respect to the cited formulas; the motif mode is an exact-signature model and the alignment mode is the `blastp` heuristic search (see §4.A2).

## 2. Scientific / Formal Basis

> A = Homology-based annotation transfer (BLAST statistics), B = Pathway over-representation (hypergeometric)

### 2.1 Domain Context

Homology-based annotation transfer is the standard way to annotate uncharacterized genes: a query is compared to characterized sequences, and the function of the best significant hit is transferred [1]. The significance of a local alignment of score S is quantified by the E-value — the expected number of equally good or better alignments arising by chance in a database of the given size [1]. Over-representation analysis (ORA) then asks whether the annotated query set contains more members of a pathway than expected from random sampling of the background gene universe [4].

### 2.A Homology-based annotation transfer

#### Core Model

For an ungapped alignment of raw score S the expected number of high-scoring segment pairs (HSPs) with score at least S is `E = K·m·n·e^(−λ·S)`, where m and n are the lengths of the two sequences and K, λ are statistical parameters of the scoring system [1]. The normalized **bit score** is `S' = (λ·S − ln K) / ln 2`, and the E-value corresponding to a bit score is `E = m·n·2^(−S')` [1]. For the BLOSUM62 scoring system, the ungapped parameters are `λ = 0.3176`, `K = 0.134` (and `H = 0.4012`), from NCBI's `blast_stat.c` `blosum62_values` table [2]. The raw self-alignment score of a matched segment is the sum of the BLOSUM62 diagonal scores over its residues (e.g. W = 11, C = 9, A = 4) [3].

#### Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Bit score S' is strictly increasing in raw score S | S' is linear in S with slope λ/ln2 > 0 [1] |
| INV-02 | `K·m·n·e^(−λ·S) = m·n·2^(−S')` | Algebraic identity of the two cited forms [1] |
| INV-03 | E-value is strictly decreasing in S | E ∝ e^(−λ·S), λ > 0 [1] |
| INV-06 | The annotation transferred is the matching DB entry with the lowest E-value | Best-hit rule; E-value ranks significance [1] |

### 2.B Pathway over-representation (hypergeometric)

#### Core Model

Given a background universe of N genes containing M members of a pathway, and a query sample of n genes of which x fall in the pathway, the right-tail over-representation p-value is `P(X ≥ x) = 1 − Σ_{i=0}^{x−1} C(M,i)·C(N−M, n−i) / C(N, n)` [4]. X follows the hypergeometric distribution (sampling n without replacement from N) [4].

#### Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-04 | p-value ∈ [0, 1] | It is a probability; result is clamped to [0,1] [4] |
| INV-05 | P(X ≥ 0) = 1; with M = 0 or n = 0, P(X ≥ x) = 0 for x ≥ 1 | Empty sum for x = 0; X = 0 surely for empty margins (SciPy `hypergeom.sf`, R `phyper`) |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| proteins | `IEnumerable<(string GeneId, string ProteinSequence)>` | required | Query genes (single-letter amino acids) | non-null; empty/whitespace sequences are skipped |
| functionDatabase | `IReadOnlyDictionary<string,(string Function,string Pathway,string Ko)>` | required | signature → annotation | non-null |
| signatureCogCategories | `IReadOnlyDictionary<string,string>?` | null | signature → COG category | — |
| database | `IReadOnlyList<FunctionalReference>` | required (alignment mode) | reference proteins | non-null; empty sequences ignored |
| maxEValue | double | 10 | E-value threshold (alignment mode) | > 0 |
| queryGenes | `IEnumerable<string>` | required | gene set of interest | non-null |
| pathwayDatabase | `IReadOnlyDictionary<string, IReadOnlyCollection<string>>` | required | pathway id → member genes | non-null |
| backgroundGenes | `IEnumerable<string>?` | null | background universe; null/empty ⇒ union of all pathway members; query genes outside it are discarded | — |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `FunctionalAnnotation` | record struct | Best-hit annotation per matched gene: Function, Pathway, KoNumber, CogCategory, EValue, BitScore |
| `PathwayEnrichment` | record struct | Per-pathway Overlap, PathwaySize, QuerySize, BackgroundSize, PValue (right-tail), AdjustedPValue (BH; see [Pathway_Enrichment_ORA](./Pathway_Enrichment_ORA.md)) |

### 3.3 Preconditions and Validation

Null `proteins`/`functionDatabase`/`queryGenes`/`pathwayDatabase` throw `ArgumentNullException`. Empty or whitespace protein sequences and empty signatures are skipped (no annotation). Signature matching and BLOSUM62 lookup are case-insensitive (ASCII); residues are scored by the NCBI matrix (B 4, Z 4, X −1, * 1, other letters as X); a signature with self-score ≤ 0 is never a hit. Genes that match no signature yield no annotation. Query and pathway genes outside the background universe are discarded (see [Pathway_Enrichment_ORA](./Pathway_Enrichment_ORA.md)).

## 4. Algorithm

> A = Homology transfer, B = Pathway enrichment

### 4.A Homology transfer

#### High-Level Steps

1. For each gene with a non-empty protein sequence, scan every database signature.
2. If the signature occurs exactly in the protein, compute the raw BLOSUM62 self-score S of the signature, then S' = (λS − ln K)/ln2 and E = K·m·n·e^(−λS) (m = protein length, n = total length of all database signatures — the database search space; no edge-effect correction).
3. Keep the candidate with the lowest E-value (best hit) and emit one `FunctionalAnnotation` per matched gene.

### 4.A2 Alignment-based transfer

`BlastProteinSearch` (`Seqeron.Genomics.Alignment`), the pipeline of `blastp -db` (NCBI C++ Toolkit
`blast_aalookup.c`, `aa_ungapped.c`, `blast_gapalign.c`, `blast_kappa.c`, `composition_adjustment/`): neighbourhood
words of length 3 (T = 11), two-hit window 40, ungapped and gapped X-drop extensions (7 / 15 / 25 bits),
composition-based statistics (`compositionBasedStatistics`, default 2 as `blastp`), Spouge-corrected E-values over
the database length, up to 500 subjects. `segFilterQuery` (default false, as `blastp`) is `-seg yes`: SEG-masked
query segments are not seeded and do not enter the ungapped parameters. The first hit of the report (lowest E-value,
then highest score, then later database entry) is transferred. Because the search is a heuristic, very short or very
weak similarities may yield no hit, as with `blastp`.

Oracle: `tools/review/oracles/B17/blastp_oracle.py` (every HSP, modes 0-3, SEG on/off) and
`functional_prediction_oracle.py` (2431 queries, identical best hits) against BLAST+ 2.12.0.

### 4.B Pathway enrichment

#### High-Level Steps

1. Build the query set and the background universe (explicit, else union of all pathway members; query genes outside it are discarded).
2. For each pathway, intersect its members with the background to get M, and count the overlap x with the query (n = query size, N = background size).
3. Compute P(X ≥ x) with `StatisticsHelper.HypergeometricUpperTail`; adjust the p-values of pathways with x > 0 by Benjamini-Hochberg; sort pathways ascending by p-value.

#### Decision Rules / Reference Tables

- Ungapped BLOSUM62 Karlin-Altschul parameters: λ = 0.3176, K = 0.134 [2].
- BLOSUM62 diagonal scores: A4 R5 N6 D6 C9 Q5 E5 G6 H8 I4 L4 K5 M5 F6 P7 S4 T5 W11 Y7 V4 [3].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `PredictFunctions` | O(g × d × L) | O(1) per hit | g genes × d database signatures × substring scan cost L; matches Registry O(n×g) [META-FUNC-001] |
| `FindPathwayEnrichment` | O(P·M̄ + Σ_p x_p) | O(N) | P pathways; hypergeometric tail by `StatisticsHelper.HypergeometricUpperTail` |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MetagenomicsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs)

- `MetagenomicsAnalyzer.PredictFunctions(...)`: best-hit homology annotation transfer with BLAST bit score / E-value.
- `MetagenomicsAnalyzer.PredictFunctionsByAlignment(...)`: best-hit transfer from a protein database search.
- `MetagenomicsAnalyzer.FindPathwayEnrichment(...)`: hypergeometric pathway over-representation.
- `MetagenomicsAnalyzer.FunctionalBitScore(rawScore)`, `ExpectedValue(rawScore, m, n)`, `Blosum62SelfScore(segment)`, `HypergeometricUpperTail(x, N, M, n)`: source-backed numeric helpers.

### 5.2 Current Behavior

Motif mode uses ordinal containment on ASCII-upper-cased strings. The suffix tree is not used (one short
search per gene × signature). The alignment mode indexes the query words once per query and
scans the database; scores and statistics come from the `Seqeron.Genomics.Alignment` BLAST classes; the hypergeometric tail and Shannon index come from
`StatisticsHelper`. Functional diversity is the natural-log Shannon index over function-name counts.

### 5.3 Conformance to Theory / Spec

#### 5.3.A Homology transfer

**Implemented:** bit score / E-value formulas [1][2]; database search space (query length × total database
length, NCBI `blast_setup.c`); NCBI BLOSUM62 [3]; the `blastp` search (composition-based statistics 0-3, optional SEG) for the alignment
mode; best-hit transfer; COG category transferred from the database entry only.

**Not implemented:** multiple reported hits per query; profile/HMM or orthology-group annotation.

#### 5.3.B Pathway enrichment

**Implemented (verbatim from the cited theory/spec):**

- Hypergeometric right-tail p-value `P(X ≥ x) = 1 − Σ_{i=0}^{x−1} C(M,i)·C(N−M,n−i)/C(N,n)` [4].
- Degenerate margins and empty sums (INV-05); query genes outside the background discarded.
- Benjamini-Hochberg adjusted p-values (`PathwayEnrichment.AdjustedPValue`); details, options and references in [Pathway_Enrichment_ORA](./Pathway_Enrichment_ORA.md).

**Intentionally simplified:**

- (none)

**Not implemented:**

- Gene-length bias correction; **users should rely on:** applying their own procedure to the returned raw p-values.

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Motif mode uses exact signature containment with standard ungapped λ/K (ASM-01) | Assumption | `blastp -ungapped` would instead derive λ/K from the query composition | accepted | Use `PredictFunctionsByAlignment` for homology search |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty/whitespace protein sequence | No annotation for that gene | Nothing to match |
| Gene matches no signature | No annotation emitted | Homology transfer needs a hit |
| Empty or null function database | No annotations | No signatures to match |
| Null `proteins`/`functionDatabase`/`queryGenes`/`pathwayDatabase` | `ArgumentNullException` | Input validation |
| Pathway overlap x = 0 (includes M = 0 and query n = 0) | p-value = 1.0, adjusted p-value 1 | Empty sum [4] |

### 6.2 Limitations

Motif mode finds only verbatim sub-sequences. The alignment mode reports one hit per query and, like `blastp`,
can miss very short or weak similarities. Pathway p-values are adjusted (Benjamini-Hochberg by default, other `p.adjust` methods and Storey q-values on request); no profile/HMM modelling.

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

**Numerical walk-through (homology transfer):** A signature "WWW" matched in a 3-residue protein. Raw score S = 3 × 11 = 33 (BLOSUM62 W diagonal [3]). Bit score S' = (0.3176·33 − ln 0.134)/ln 2 = 18.0202932787533. E-value (m = n = 3) = 0.134·3·3·e^(−0.3176·33) = 3.3852730346546 × 10⁻⁵, equal to 3·3·2^(−18.0202932787533) [1].

**Numerical walk-through (enrichment):** N = 8000, M = 400, n = 100, x = 20 ⇒ P(X ≥ 20) = 7.88 × 10⁻⁸ [4].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [MetagenomicsAnalyzer_PredictFunctions_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_PredictFunctions_Tests.cs) — covers INV-01..INV-06.
- Evidence: [META-FUNC-001-Evidence.md](../../../docs/Evidence/META-FUNC-001-Evidence.md)

## 8. References

1. Altschul SF, Gish W, Miller W, Myers EW, Lipman DJ. 1990. Basic local alignment search tool. J Mol Biol 215(3):403–410. NCBI BLAST tutorial "The Statistics of Sequence Similarity Scores". https://www.ncbi.nlm.nih.gov/BLAST/tutorial/Altschul-1.html
2. NCBI C BLAST Toolkit. blast_stat.c (`blosum62_values` ungapped Karlin-Altschul parameters). https://www.ncbi.nlm.nih.gov/IEB/ToolBox/C_DOC/lxr/source/algo/blast/core/blast_stat.c
3. Henikoff S, Henikoff JG. 1992. Amino acid substitution matrices from protein blocks (BLOSUM62). NCBI matrix file. https://ftp.ncbi.nlm.nih.gov/blast/matrices/BLOSUM62
4. PNNL Computational Mass Spectrometry. Proteomics Data Analysis in R/Bioconductor, §8.2 Over-Representation Analysis. https://pnnl-comp-mass-spec.github.io/proteomics-data-analysis-tutorial/ora.html
