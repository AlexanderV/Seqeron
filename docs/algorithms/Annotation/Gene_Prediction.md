# Gene Prediction

| Field | Value |
|-------|-------|
| Algorithm Group | Annotation |
| Test Unit ID | ANNOT-GENE-001 |
| Related Projects | Seqeron.Genomics |
| Implementation Status | Simplified default; Prodigal start model opt-in (genome-trained) |
| Last Reviewed | 2026-09-28 |

## 1. Overview

Gene prediction in this repository is a prokaryote-oriented, ORF-first heuristic. `GenomeAnnotator.PredictGenes(...)` converts qualifying ORFs into `CDS` annotations, while `FindRibosomeBindingSites(...)` separately scans upstream regions for Shine-Dalgarno-like motifs. The implementation is deterministic for its fixed codon and motif sets, but it does not implement a trained promoter or coding-potential model. Nested start codons that share one stop are collapsed to a single gene (first start, longest ORF), but overlaps between ORFs with different stops are not resolved. It is therefore best understood as annotation scaffolding rather than a substitute for specialized gene finders such as GLIMMER or GeneMark.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

The current document models prokaryotic genes as continuous coding regions without introns. In that model, an annotated coding sequence is associated with a start codon, a stop codon, and often upstream regulatory signals such as promoter elements and a ribosome-binding site. The current document identifies the canonical bacterial promoter elements as the `-35` box (`TTGACA`) and the `-10` box (`TATAAT`), and it describes the Shine-Dalgarno (SD) ribosome-binding sequence as an upstream translation-initiation signal that base-pairs with the `3'` end of `16S` rRNA.

The same source material describes the bacterial SD consensus as `AGGAGG` (or `AGGAGGU` in the E. coli form cited in the document), with shorter variants — every contiguous sub-motif of length ≥ 4: `GGAGG`, `AGGAG`, `GGAG`, `GAGG`, and `AGGA` (the exact-match motif set of Prodigal's `shine_dalgarno_exact()`, whose 4-base class is labelled `AGGA/GGAG/GAGG`). The cited range for SD placement is `4` to `15` nucleotides upstream of the start codon, with Chen et al. (1994) reporting an optimal aligned spacing of `5` nucleotides from the motif `3'` end to the start codon.

### 2.2 Core Model

The gene-finding model documented here combines two classical signals:

- A coding candidate is an ORF bounded by an accepted start codon and an in-frame stop codon.
- A potential translation-initiation signal is a Shine-Dalgarno-like motif located a short distance upstream of the start codon.

For a start codon at index $s$ and a stop codon beginning at index $t$ in the same frame, the candidate coding interval spans $[s, t + 3)$. The upstream SD distance is measured from the motif `3'` end to the first nucleotide of the start codon, so only motifs with aligned spacing in the supported interval are considered valid initiation-site candidates.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | The target gene structure is prokaryotic and can be approximated as a continuous ORF without introns | Eukaryotic genes with introns or alternative splicing are not represented correctly |
| ASM-02 | Translation initiation can be approximated by short Shine-Dalgarno-like sequence motifs upstream of the start codon | Genes that rely on different initiation signals may not receive supporting RBS hits |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-00 | At most one predicted gene per (strand, stop codon); it starts at the most upstream in-frame start after the previous stop | `PredictGenes(...)` groups ORFs by stop and keeps the longest (EMBOSS getorf `-find 1`; Prodigal selects one start per stop) |
| INV-01 | Every predicted gene is derived from an ORF that begins with `ATG`, `GTG`, or `TTG` and ends with `TAA`, `TAG`, or `TGA` | `PredictGenes(...)` delegates to the canonical ORF finder with `requireStartCodon: true` |
| INV-02 | Every predicted gene has valid genomic bounds and a frame attribute in `{1, 2, 3}` | `PredictGenes(...)` emits `GeneAnnotation` records from `OpenReadingFrame` values and preserves the positive frame index |
| INV-03 | Every reported RBS hit lies between `minDistance` and `maxDistance` from the associated start codon | `FindRibosomeBindingSites(...)` checks aligned spacing before emitting a hit |
| INV-04 | The current RBS scores are bounded between `4/6` and `1.0` for the supported motif library | The implementation normalizes motif length against the 6-base consensus length |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `dnaSequence` | `string` | required | DNA sequence analyzed by both `PredictGenes(...)` and `FindRibosomeBindingSites(...)` | Case-insensitive; null or empty input yields no results in these two helpers |
| `minOrfLength` | `int` | `100` | Minimum ORF length in amino acids for `PredictGenes(...)` | Applied to ORFs before annotation records are created |
| `prefix` | `string` | `"gene"` | Prefix used when generating sequential gene IDs | The implementation appends `_{number:D4}` |
| `upstreamWindow` | `int` | `20` | Upstream search window for `FindRibosomeBindingSites(...)` | Used to bound the motif scan before each qualifying ORF start |
| `minDistance` | `int` | `4` | Minimum aligned distance from SD motif `3'` end to start codon | Must be less than or equal to `maxDistance` for meaningful scans |
| `maxDistance` | `int` | `15` | Maximum aligned distance from SD motif `3'` end to start codon | Values beyond this range are filtered out |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `PredictGenes(...)` | `IEnumerable<GeneAnnotation>` | Sequence of gene annotations derived from qualifying ORFs |
| `GeneId` | `string` | Sequential identifier such as `gene_0001` or `test_0001` |
| `Start` | `int` | 0-based inclusive start coordinate of the ORF-derived gene annotation |
| `End` | `int` | 0-based exclusive end coordinate of the ORF-derived gene annotation |
| `Strand` | `char` | `+` for forward-strand genes and `-` for reverse-strand genes |
| `Type` | `string` | Always `CDS` in the current implementation |
| `Product` | `string` | Always `hypothetical protein` in the current implementation |
| `Attributes` | `IReadOnlyDictionary<string, string>` | Includes `frame`, `protein_length`, and `translation` |
| `FindRibosomeBindingSites(...)` | `IEnumerable<(int position, string sequence, double score)>` | Sequence of upstream SD-like motif hits |
| `position` | `int` | 0-based genomic start of the detected motif |
| `sequence` | `string` | Matched SD-like motif string |
| `score` | `double` | Length-normalized motif score in the current implementation |

### 3.3 Preconditions and Validation

Both `PredictGenes(...)` and `FindRibosomeBindingSites(...)` return an empty sequence for null or empty input. Codon and motif matching are case-insensitive because the implementation uppercases scanned substrings internally. Neither helper performs full alphabet validation, so non-`A/C/G/T` characters are only relevant when they prevent exact start, stop, or motif matches. `PredictGenes(...)` returns ORF-derived coordinates in the repository's internal 0-based, end-exclusive convention. `FindRibosomeBindingSites(...)` first discovers ORFs and then scans only forward-strand ORFs for upstream motifs, so sequences without a qualifying ORF yield no RBS hits even if an SD-like motif is present.

## 4. Algorithm

### 4.1 High-Level Steps

1. Find ORFs across both strands using the repository's canonical ORF finder.
2. For `PredictGenes(...)`, keep ORFs whose translated length is at least `minOrfLength`, keep only the longest ORF (first start) per stop codon and strand, order them by genomic start coordinate, and emit `GeneAnnotation` records with sequential IDs and fixed metadata.
3. For `FindRibosomeBindingSites(...)`, find ORFs with a minimum length of `30` amino acids, inspect the upstream region before each forward-strand ORF, and scan that region for exact SD-like motifs.
4. Emit only those motif hits whose aligned distance from the motif `3'` end to the ORF start lies within `[minDistance, maxDistance]`; per start codon keep only maximal hits (a hit contained in another in-range hit is the same site), and report each (position, motif) once even if it lies upstream of several nested starts.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

| Category | Values / Rule |
|----------|---------------|
| Start codons | `ATG`, `GTG`, `TTG` |
| Stop codons | `TAA`, `TAG`, `TGA` |
| SD-like motif library | `AGGAGG`, `GGAGG`, `AGGAG`, `GGAG`, `GAGG`, `AGGA` (all contiguous ≥4-nt substrings of AGGAGG) |
| RBS scoring | `score = motif.Length / 6.0` — declared heuristic (see §5.3) |
| SD distance measurement | Aligned spacing from motif `3'` end to the first nucleotide of the start codon |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `PredictGenes(...)` | `O(n + m log m)` | `O(m)` | `n` = sequence length, `m` = ORFs materialized and then sorted by start coordinate |
| `FindRibosomeBindingSites(...)` | `O(n + m × upstreamWindow)` | `O(m)` | Includes ORF discovery plus motif scans over a fixed motif library |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [GenomeAnnotator.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/GenomeAnnotator.cs)

- `GenomeAnnotator.PredictGenes(string, int, string)`: Converts canonical ORFs into `GeneAnnotation` records.
- `GenomeAnnotator.FindRibosomeBindingSites(string, int, int, int)`: Scans upstream regions of qualifying ORFs for SD-like motifs.
- `GenomeAnnotator.FindOrfs(string, int, bool, bool)`: Underlying ORF finder used by both helpers.

### 5.2 Current Behavior

Repository-specific behavior confirmed by source and tests:

- `PredictGenes(...)` calls `FindOrfs(...)` with `searchBothStrands: true` and `requireStartCodon: true`, then sorts the resulting ORFs by `Start` before generating gene IDs.
- Nested ORFs that share a stop codon are collapsed to one `CDS` (the longest, i.e. first start after the previous in-frame stop), matching EMBOSS getorf `-find 1` (cross-checked on a 326-nt construct: getorf 6.6.0 `[3 - 176]`, `[324 - 190] (REVERSE SENSE)` ↔ `+ [2,179)`, `− [186,324)`). ORFs with different stops are all emitted, overlapping or not.
- Every emitted annotation has `Type = "CDS"` and `Product = "hypothetical protein"`.
- The emitted attributes are `frame`, `protein_length`, and `translation`; `protein_length` trims the terminal `*` from the translated protein, while `translation` preserves the raw translated sequence.
- `FindRibosomeBindingSites(...)` internally uses `FindOrfs(dnaSequence, minLength: 30)` and then filters to forward-strand ORFs before scanning upstream windows.
- The default RBS score is motif length / 6 (`RbsScoreMode.MotifLength`, backward compatible). `RbsScoreMode.LogOdds` returns the Prodigal log-odds weight of the hit's motif/spacer bin from an `RbsModel` trained on the input genome (`TrainRbsModel`).
- `PredictGenes(..., StartSelection.LongestOrf)` is the default; `ProdigalScore` picks, per stop, the start with the best Prodigal coding + RBS + start-type + upstream score; `ProdigalDynamicProgramming` runs the complete Prodigal gene model (gene set identical to Prodigal V2.6.3 on E. coli K-12: 4314/4314, S. enterica Typhi CT18: 4676/4676; see `docs/Evidence/ANNOT-GENE-001-Evidence.md`).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- ORF-based identification of continuous coding candidates.
- Recognition of the start codons `ATG`, `GTG`, and `TTG` and the stop codons `TAA`, `TAG`, and `TGA`.
- Shine-Dalgarno-like motif scanning in an upstream distance-constrained window.

**Intentionally simplified:**

- `PredictGenes(...)` uses ORF structure only and does not incorporate promoter boxes or RBS scores into the generated gene annotations; **consequence:** the gene list is not ranked or filtered by upstream regulatory evidence.
- `PredictGenes(...)` by default picks the first (most upstream) start per stop and emits every stop-distinct ORF; **consequence:** with the default start selection start sites are not refined by RBS/coding evidence (64 % of Prodigal's starts on E. coli K-12). Opt in with `StartSelection.ProdigalScore` (98.5 % of stop-shared starts identical to Prodigal) or `ProdigalDynamicProgramming` (100 %, also reconciles overlapping ORFs).
- `FindRibosomeBindingSites(...)` by default uses a fixed motif library and length-normalized scores; **consequence:** the default scores do not model initiation strength or spacer effects. The published genome-trained model is available as `RbsScoreMode.LogOdds` (Prodigal `train_starts_sd`: 28 motif/spacer bins, ln(freq in genes / freq among candidate starts), clamped ±4; trained self-supervised on the input genome). The RBS Calculator (Salis et al. 2009, thermodynamic mRNA–16S folding) is not implemented.
- `FindRibosomeBindingSites(...)` scans forward-strand ORFs only; **consequence:** reverse-strand genes get no RBS record from it. Use `FindRibosomeBindingSitesBothStrands(...)` (MCP `find_ribosome_binding_sites` `strand = both`, B11 F50) for both strands.

**Not implemented:**

- Prodigal metagenomic mode (`StartSelection.Metagenomic`, `PredictGenesMetagenomic`, F67): no training on the input; each of 49 built-in clean-room models (trained by `TrainRbsModel` on RefSeq genomes, `Data/prodigal_meta_models.LICENSE.md`; Prodigal's GPLv3 tables are not used) whose GC is in Prodigal's window (`low = 0.88495 gc - 0.0102337` <= 0.65, `high = 0.86596 gc + 0.1131991` >= 0.35) scores all nodes (short-fragment rules for slen < 3000: `META_PEN` 7.5 coding penalty, `10.31 - 0.004 slen`, `5 sqrt(slen)`) and runs the gene-model DP; the best path score wins. Held-out (16 genomes, 4,656 contigs / 33 replicons) stop-match F1 0.9459 / 0.9542 vs `prodigal -p meta` 0.9426 / 0.9528 and start+stop F1 0.8519 / 0.8572 vs 0.8398 / 0.8495 (Evidence F67). Translation tables 1-25 except 7, 8, 17-20 (`translationTable`, Prodigal `-g`; stops from `GeneticCode`, Prodigal's own ATG/GTG/TTG start subset per table, table 24: Prodigal stops at TGA although NCBI reads Trp; every mode, ORF scans included, uses Prodigal's stop set TAA/TAG/TGA with the table-24 residues, R3-3 / F58) and multi-record input (`PredictGenes(IEnumerable<string> records, ...)` / `TrainRbsModel(IEnumerable<string>)`: training on `r1 + TTAATTAATTAA + r2 + ... + TTAATTAATTAA`, per-record gene calls with record index and record-local coordinates) are supported and identical to `prodigal -g` / a multi-record FASTA (training file bit-identical, gene sets identical; Evidence R2-8). Genomes without Shine-Dalgarno usage (`uses_sd` = 0, e.g. *Bacteroides*) are supported: Prodigal's motif-discovery start trainer (`train_starts_nonsd`) runs automatically after its SD-usage decision (`RbsModel.UsesShineDalgarno` = false, `MotifWeight`, `NoMotifWeight`); on the B. fragilis chromosome (5.15 Mb) the model equals Prodigal's training file and 4284/4284 genes are identical.

- Promoter `-10` / `-35` scoring integrated into gene prediction; **users should rely on:** [Promoter_Detection.md](Promoter_Detection.md) for the repository's separate promoter-motif helper.
- Comparative gene-finding models; organism-specific training is available as the self-trained Prodigal model (`RbsModel`, `StartSelection.ProdigalScore` / `ProdigalDynamicProgramming`), including non-Shine-Dalgarno genomes, translation tables 1-25 and multi-record input (B11 F44/F54/F55/F58).
- RBS Calculator (Salis et al. 2009) thermodynamic initiation model: a different published tool (declined, B11 R3); the Prodigal log-odds RBS model is implemented.
- Eukaryotic intron-aware gene prediction in `PredictGenes`; **users should rely on:** [Gene_Structure_Prediction.md](../Splicing/Gene_Structure_Prediction.md) (`PredictGeneStructureDp`).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | RBS detection is separate from gene prediction | Deviation | Users must combine `PredictGenes(...)` and `FindRibosomeBindingSites(...)` results themselves if they want joint interpretation | accepted | `PredictGenes(...)` does not call the RBS helper |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Null or empty sequence | Returns no genes and no RBS hits | Both helpers short-circuit through the underlying ORF scan |
| No valid ORF | Returns no genes and no RBS hits | RBS scanning is ORF-driven |
| Lowercase or mixed-case input | Handled identically to uppercase DNA | Codon and motif scans uppercase substrings internally |
| Reverse-strand ORF | Gene coordinates are remapped to the original forward coordinate system and `Strand = '-'` | `PredictGenes(...)` uses remapped `OpenReadingFrame` coordinates |
| ORFs below `minOrfLength` | Excluded from `PredictGenes(...)` | Length filtering happens before annotation generation |
| Full `AGGAGG` motif outside `[minDistance, maxDistance]` | Filtered out even if a shorter motif at the same locus still qualifies | Aligned spacing is measured after subtracting the specific motif length |

### 6.2 Limitations

The default `PredictGenes` is a simple ORF-based predictor (longest ORF per stop). The opt-in Prodigal modes (`StartSelection.ProdigalScore` / `ProdigalDynamicProgramming`, Hyatt et al. 2010) add a genome-trained start / coding model, overlap reconciliation, non-SD genomes, translation tables 1-25 and multi-record input, verified against the Prodigal V2.6.3 binary; metagenomic mode with clean-room built-in models (`StartSelection.Metagenomic`, F67); remaining limits: no promoter scoring in gene calls, no thermodynamic RBS model, and no eukaryotic introns (see `PredictGeneStructureDp`).

## 8. References

1. Wikipedia contributors. Gene prediction. https://en.wikipedia.org/wiki/Gene_prediction
2. Wikipedia contributors. Shine-Dalgarno sequence. https://en.wikipedia.org/wiki/Shine-Dalgarno_sequence
3. Wikipedia contributors. Ribosome-binding site. https://en.wikipedia.org/wiki/Ribosome-binding_site
4. Shine J, Dalgarno L. Determinant of cistron specificity in bacterial ribosomes. Nature. 1975;254:34-38.
5. Chen H, Bjerknes M, Kumar R, Jay E. Determination of the optimal aligned spacing between the Shine-Dalgarno sequence and the translation initiation codon. Nucleic Acids Research. 1994;22(23):4953-4957.
6. Laursen BS, Sorensen HP, Mortensen KK, Sperling-Petersen HU. Initiation of protein synthesis in bacteria. Microbiology and Molecular Biology Reviews. 2005;69(1):101-123.
7. Stormo GD, Schneider TD, Gold L, Ehrenfeucht A. Characterization of translational initiation sites in E. coli. Nucleic Acids Research. 1982;10(9):2971-2996.
8. Hyatt D, Chen GL, LoCascio PF, Land ML, Larimer FW, Hauser LJ. Prodigal: prokaryotic gene recognition and translation initiation site identification. BMC Bioinformatics. 2010;11:119. Source code: https://raw.githubusercontent.com/hyattpd/Prodigal/GoogleImport/sequence.c (`shine_dalgarno_exact`, `shine_dalgarno_mm`), `node.c` (`rbs_score`, `train_starts_sd`), `gene.c` (RBS bin labels).
9. EMBOSS 6.6.0 getorf (`-find 1`), numeric reference for one gene per stop codon.
