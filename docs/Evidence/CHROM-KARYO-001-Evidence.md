# CHROM-KARYO-001: Karyotype Analysis Evidence

**Test Unit ID:** CHROM-KARYO-001  
**Area:** Chromosome Analysis  
**Date:** 2026-12-22  
**Status:** Complete  

---

## Authoritative Sources

### Primary Sources

1. **Wikipedia - Karyotype**
   - URL: https://en.wikipedia.org/wiki/Karyotype
   - Key concepts:
     - A karyotype is the general appearance of the complete set of chromosomes in a cell
     - Normal human diploid karyotype: 46 chromosomes (22 autosomal pairs + 2 sex chromosomes)
     - Karyotype notation: 46,XX (female) or 46,XY (male)
     - Autosomes numbered 1-22, from largest to smallest
     - Human chromosome groups A-G based on size and centromere position
   - Verified: 2026-03-08

2. **Wikipedia - Ploidy**
   - URL: https://en.wikipedia.org/wiki/Ploidy
   - Key concepts:
     - Ploidy is the number of complete sets of chromosomes in a cell
     - Monoploid (1 set), Diploid (2 sets), Triploid (3 sets), Tetraploid (4 sets), etc.
     - Humans: 2n = 46, n = 23
     - Polyploidy common in plants, rare in animals
     - Euploidy (normal set count) vs Aneuploidy (abnormal individual chromosome count)
   - Verified: 2026-03-08

3. **Wikipedia - Aneuploidy**
   - URL: https://en.wikipedia.org/wiki/Aneuploidy
   - Key concepts:
     - Aneuploidy = abnormal number of individual chromosomes (NOT whole-set changes)
     - Terminology is based on **absolute copy count**:
       - Nullisomy: 0 copies (NOT on the Aneuploidy page — its copy-number table starts at 1 = Monosomy; sourced instead to Wikipedia "Nullisomic" (https://en.wikipedia.org/wiki/Nullisomic, fetched 2026-10-14): "the lack of both the normal chromosomal pairs for a species (2n-2)", i.e. 0 copies of that chromosome)
       - Monosomy: 1 copy (e.g., Turner syndrome 45,X)
       - Disomy: 2 copies (normal for diploid)
       - Trisomy: 3 copies (e.g., Down syndrome: Trisomy 21)
       - Tetrasomy: 4 copies
       - Pentasomy: 5 copies
     - Sex chromosome tetrasomy and pentasomy (XXXX, XXXXY, etc.) documented in humans
     - Most autosomal trisomies are lethal; survivable: Trisomy 21, 18, 13
   - Verified: 2026-03-08

4. **Sex chromosome aneuploidies (PMC10491423)** — search extract read 2026-12-22, page not opened
   - "The most common SCAs are 45,X; and the three trisomies 47,XXX; 47,XXY; and 47,XYY": the term counts all sex chromosomes together.

5. **Ginkgo** (Garvin et al. 2015, Nat Methods 12:1058) — `scripts/process.R` opened 2026-12-22 (raw.githubusercontent.com/robertaboukhalil/ginkgo/master)
   - "Determine Copy Number (SoS Method)": grid 1.5–6 step 0.05, minimise Σ(x − round x)²; a FACS estimate restricts candidates to |m − estimate| < 0.4.

6. **CNVkit** `cnvlib/call.py`: n = r · 2^log2, i.e. 2 · ratio for a diploid reference (the `DetectPloidy` formula).

7. **NCBI RefSeq accession format** — NLM search extract read 2026-12-22: two-letter prefix, underscore, six or more digits.

8. **ISCN 2020 errata** — search extract read 2026-12-22: `81<3n>,XXX,…` states the reference ploidy explicitly, as `expectedPloidyLevel` does.

---

## Key Algorithms and Invariants

### 1. AnalyzeKaryotype

**Purpose:** Analyze karyotype from chromosome data to detect aneuploidy and classify chromosomes.

**Algorithm Steps (from sources):**
1. Separate sex chromosomes from autosomes
2. Group autosomes by base chromosome name (strip copy suffixes)
3. Count copies of each chromosome group
4. Compare counts against expected ploidy level; compare the total number of sex chromosomes in the same way
5. Label aneuploidy using **standard cytogenetic nomenclature** based on absolute copy count

**Invariants:**
- TotalChromosomes = AutosomeCount + SexChromosomeCount
- TotalGenomeSize = Σ(chromosome lengths)
- MeanChromosomeLength = TotalGenomeSize / TotalChromosomes
- HasAneuploidy = true IFF any chromosome group has count ≠ expectedPloidy

### 2. DetectPloidy

**Purpose:** Detect ploidy level from normalized read depth data.

**Algorithm Steps:**
1. If empty input → return (2, NaN) — default diploid, nothing measured
2. Calculate **true median** from sorted depth values (average of two middle elements for even counts)
3. Compute ratio: medianDepth / expectedDiploidDepth
4. Estimate ploidy: round(ratio × 2)
5. Clamp to [1, maxPloidy] (default 8)
6. Return ratio × 2 as `UnroundedPloidy`

**Invariants:**
- PloidyLevel ∈ [1, maxPloidy]
- PloidyLevel = clamp(round(UnroundedPloidy))
- Diploid (ploidy=2): ratio ≈ 1.0
- Tetraploid (ploidy=4): ratio ≈ 2.0

---

## Test Datasets

### From Wikipedia / Standard Biology

| Scenario | Input | Expected Output | Source |
|----------|-------|-----------------|--------|
| Normal diploid human | 22 autosome pairs + XX/XY | 46 chromosomes, no aneuploidy | Wikipedia Karyotype |
| Klinefelter syndrome (47,XXY) | XXY | HasAneuploidy=true, "Trisomy" | PMC10491423 |
| Trisomy 21 (Down syndrome) | 3 copies of chr21 | HasAneuploidy=true, "Trisomy" | Wikipedia Aneuploidy |
| Turner syndrome (45,X) | Single X, missing Y | HasAneuploidy=true, "Monosomy" | Wikipedia Aneuploidy |
| Disomy in tetraploid | 2 copies in tetraploid | HasAneuploidy=true, "Disomy" | Wikipedia Aneuploidy |
| Tetrasomy | 4 copies of a chr in diploid | HasAneuploidy=true, "Tetrasomy" | Wikipedia Aneuploidy |
| Pentasomy | 5 copies of a chr in diploid | HasAneuploidy=true, "Pentasomy" | Wikipedia Aneuploidy |
| Diploid depth | ratio ≈ 1.0 | ploidy=2 | Wikipedia Ploidy |
| Tetraploid depth | ratio ≈ 2.0 | ploidy=4 | Wikipedia Ploidy |
| Haploid depth | ratio ≈ 0.5 | ploidy=1 | Wikipedia Ploidy |

---

## Design Decisions

| ID | Decision | Rationale |
|----|----------|-----------|
| DD1 | Empty chromosome input → empty karyotype, no aneuploidy | Graceful degradation for edge case |
| DD2 | Empty depth input → (ploidy=2, unrounded=NaN) | Diploid is most common default; NaN signals no data |
| DD3 | Ploidy clamped to [1, maxPloidy], default 8 | Practical default, adjustable; higher ploidy exists in nature (plants, polytene chromosomes up to 1024-ploid per Wikipedia) but is outside typical analysis scope |
| DD4 | Nullisomy (0 copies) needs `expectedAutosomes` | An absent chromosome can only be detected against a list of expected ones |
| DD5 | Disomy (2 copies) is only aneuploidy in non-diploid contexts | In diploid organisms 2 copies is normal (never triggers); in polyploid contexts, 2 copies is correctly labeled Disomy per ISCN |

---

## Reference values (Ginkgo SoS and numpy, `tools/review/oracles/B19/karyo_ploidy_oracle.py`)

| Profile (depth × bins) | Prior | Ploidy | SoS |
|---|---|---|---|
| 1×60, 1.5×20, 0.5×20 | – | 2.0 | 0 |
| 1×60, 1.5×20, 0.5×20 | 4.1 | 4.0 | 0 |
| 30×50, 20×30, 40×15, 10×5 | – | 2.75 | 0 |
| 4×70, 3×20, 5×10 | – | 3.9 | 0 |
| 2.02×40, 2.95×25, 1.04×10, 4.1×15 | – | 2.5 | 0.21333579955109663 |
| 7×10 (flat) | – / 4 | 2.0 / 4.0 | 0 |

## Deviations and Assumptions

- The former confidence of `DetectPloidy`, a distance-to-integer score without a published source, was replaced by the unrounded value (2026-12).
- Y without X (46,YY) is reported as `Nullisomy chrX`. Source: PMC9784364 (doi:10.2478/raon-2022-0038), full text read through Europe PMC
  2026-12-23: "46, YY embryos are presumed to be non-viable". The analogous rule for W without Z is an inference (the ZW
  homogametic parent always gives Z), not a quotation.
