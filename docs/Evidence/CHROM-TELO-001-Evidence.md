# CHROM-TELO-001 Evidence Document

## Test Unit
**ID:** CHROM-TELO-001
**Title:** Telomere Analysis
**Area:** Chromosome
**Date:** 2026-02-01

---

## Sources

### Primary Sources

1. **Wikipedia - Telomere**
   - URL: https://en.wikipedia.org/wiki/Telomere
   - Last accessed: 2026-02-01
   - Authority: Encyclopedic, peer-reviewed references

2. **Meyne et al. (1989)** - Conservation of the human telomere sequence (TTAGGG)n among vertebrates
   - DOI: 10.1073/pnas.86.18.7049
   - PMID: 2780561
   - Key finding: TTAGGG is conserved across all vertebrates

3. **Cawthon (2002)** - Telomere measurement by quantitative PCR
   - DOI: 10.1093/nar/30.10.e47
   - PMID: 12000852
   - Key finding: T/S ratio is proportional to average telomere length

4. **Blackburn & Gall (1978)** - Nobel Prize-winning work on telomere structure
   - DOI: 10.1016/0022-2836(78)90294-2
   - PMID: 642006

5. **seqtk telo** (H. Li, seqtk 1.5-r133, `stk_telo` in seqtk.c) — reference algorithm for sequence-based telomere tract detection at contig/chromosome ends
   - Source opened: https://raw.githubusercontent.com/lh3/seqtk/master/seqtk.c (compiled locally, 2026-09-28)
   - Algorithm: hits = k-mers equal to any rotation of the motif; +1 hit / −p miss (p=1), maximal cumulative score from each end, X-drop stop (d=2000), min score 300 for reporting

6. **teloscope** (vgl-hub, MIT, commit 215ca96) — reference for interstitial telomeric repeats and variant patterns
   - Source opened: docs/algorithm.md, docs/parameters.md; compiled and run locally, 2026-12-23
   - Interstitial arrays = maximal scoring segments (Ruzzo & Tompa 1999) with at least four exact canonical repeats
   - `tools/review/oracles/B19/telo_interstitial_oracle.py`: 180 intact arrays with variants in 60 sequences, all found by both (edges differ by partial units only); 400 random sequences equal the definition-based oracle; 511 terminal tracts equal `seqtk telo`

7. **NHANES 1999-2000, TELO_A documentation** (page opened 2026-12-23): bp = 3,274 + 2,413 × (T/S), from TRF Southern blots of IMR90 DNA at different population doublings; comparable only with the same reference standard and procedures

8. **Levy et al. (1992)**, J Mol Biol 225:951 (abstract): about 50 bp lost per generation in human fibroblasts

9. **Hemann et al. (2001)**, Cell 107:67 (abstract): the shortest telomeres, not the average, limit survival — any short tract is critical

---

## Key Biological Facts

### Telomere Structure
- **Vertebrate telomere repeat:** TTAGGG (5' to 3' toward chromosome end) — Wikipedia; Meyne et al. (1989)
- **Reverse complement (5' end):** CCCTAA
- **Repeat unit length:** 6 base pairs
- **Human telomere length:** Many kilobases; shortens with age at ~50–100 bp per cell division — Wikipedia
- **Critically short telomeres** trigger DNA damage response and cellular senescence — Wikipedia. Implementation default threshold: 3,000 bp (configurable parameter)

### Telomere Orientation
- **3' end (chromosome terminus):** Contains TTAGGG repeats extending toward the end
- **5' end (chromosome start):** Contains CCCTAA repeats (reverse complement of TTAGGG)
- **3' overhang:** 75–300 bases of single-stranded TTAGGG at very end

### Species Variation (from Wikipedia table)
| Organism | Telomeric Repeat |
|----------|------------------|
| Human, mouse, Xenopus | TTAGGG |
| Arabidopsis thaliana | TTTAGGG |
| Tetrahymena | TTGGGG |
| S. cerevisiae | TGTGGGTGTGGTG (from RNA template) |
| Bombyx mori | TTAGG |

---

## Measurement Methods

### T/S Ratio (qPCR Method)
- **Source:** Cawthon (2002)
- **Principle:** Ratio of telomere repeat copy number (T) to single-copy gene copy number (S)
- **Formula:** Telomere length ∝ T/S ratio
- **Linear relationship:** length = referenceLength × (tsRatio / referenceRatio)

### Reference Values
- Reference telomere length for T/S ratio calculations: configurable (default 7,000 bp)
- T/S ratio of 1.0 corresponds to reference sample length — Cawthon (2002)

---

## Edge Cases (Documented)

### Empty/Null Sequences
- Empty sequence → no telomere detected, not critically short (no tract is measured)
- Null handling → implementation-specific

### Minimum Telomere Length Thresholds
- Configurable detection threshold (default 300 bp: teloscope `-l/--min-block-length`, "shortest telomere kept, start to end", docs/parameters.md; seqtk telo has a minimum score of 300)
- Lower thresholds increase sensitivity; higher thresholds reduce false positives

### Repeat Purity
- Biological telomeres show some divergence from perfect repeats
- Implementation (2026-09 review) follows seqtk telo: a position is a hit when its k-mer is a rotation of the motif; purity = hits / scored positions within the reported tract (> 1/2 for any tract with penalty 1). The former 70% phase-anchored window threshold was replaced (it missed tracts ending in a partial repeat unit).

### Critical Length Assessment
- Critically short telomeres trigger DNA damage response and cellular senescence — Wikipedia
- Implementation default critical threshold: 3,000 bp (configurable parameter, not a fixed biological constant)

---

## Implementation Notes

### Algorithm Design
The implementation should:
1. Search for CCCTAA repeats at 5' end (looking from start)
2. Search for TTAGGG repeats at 3' end (looking from end)
3. Score motif-rotation hits (+1) and misses (−penalty) inward from each end; tract = maximal-score prefix/suffix (seqtk telo)
4. Track both length and purity

### Test Datasets

| Test Case | Sequence Pattern | Expected Result |
|-----------|-----------------|-----------------|
| 3' telomere | [1000 A's] + [200× TTAGGG] | Has3PrimeTelomere=true, length=1200, purity=1.0 |
| 5' telomere | [200× CCCTAA] + [1000 A's] | Has5PrimeTelomere=true, length=1200, purity=1.0 |
| Both ends | [CCCTAA×150] + [1000 A's] + [TTAGGG×150] | Both detected, length=900 each (seqtk telo) |
| No telomere | [1000 A's] | Neither detected, lengths=0 |
| Empty | "" | Neither detected, not critically short |
| Short telomere | [1000 A's] + [TTAGGG×50] | Detected if min threshold ≤ 300 |
| Divergent repeats | [1000 A's] + 200 units, every 10th TTAGGA | Has3Prime=true, length=1194, purity=1075/1189 (seqtk telo) |
| Non-motif hexamer tract | [1000 A's] + [TTAGGA×200] | not detected, length 0 (seqtk telo) |
| Terminal partial unit | [1000 A's] + [TTAGGG×200] + TTAG | length=1204 (seqtk telo) |
| 5' offset | AA + [CCCTAA×200] + [1000 A's] | length5=1202 (seqtk telo) |
| N inside tract | [1000 A's] + TTAGGG×100 + N + TTAGGG×100 | length=1201, purity=1190/1196 (seqtk telo) |
| Long telomere | [1000 A's] + [TTAGGG×2000] | Has3Prime=true, length=12000, purity=1.0 |
| SearchLength limited | [1000 A's] + [TTAGGG×200], searchLen=600 | length=600 (truncated by search window) |

---

## T/S Ratio Test Cases

| T/S Ratio | Reference Ratio | Reference Length | Expected Length |
|-----------|-----------------|------------------|-----------------|
| 1.0 | 1.0 | 7000 | 7000 |
| 1.5 | 1.0 | 7000 | 10500 |
| 0.5 | 1.0 | 7000 | 3500 |
| 2.0 | 1.0 | 7000 | 14000 |
| 1.0 | 2.0 | 7000 | 3500 |
| 0.0 | 1.0 | 7000 | 0 |

---

## Invariants

1. **Length non-negative:** TelomereLength ≥ 0
2. **Purity range:** 0 ≤ RepeatPurity ≤ 1
3. **Threshold consistency:** Has5Prime/3Prime=true implies length ≥ minTelomereLength
4. **Critical flag logic:** IsCriticallyShort = 0 < length < criticalLength at either end
5. **T/S ratio linearity:** EstimatedLength = referenceLength × (tsRatio / referenceRatio)
6. **Repeat orientation:** 5' end expects reverse complement, 3' end expects forward repeat

---

## Deviations and Assumptions

None — all test rationale and implementation decisions are verified against cited sources:
- Telomere repeat sequences: Wikipedia telomere table; Meyne et al. (1989)
- T/S ratio proportionality: Cawthon (2002) — r² = 0.677 correlation with Southern blot TRF
- 5'/3' orientation: Wikipedia chromosome structure
- `minTelomereLength` = 300: teloscope (see above); 500 before 2026-12 had no source
- `criticalLength` = 3000: "short telomeres (ie … less than 3 kb)", Sanchez-Vazquez et al. 2021, Aging 13:1-15, doi:10.18632/aging.202463 (PMC7835063), HT Q-FISH of human blood cells. It is a convention, not a limit of function: Capper et al. 2007, Genes Dev 21:2495-2508, doi:10.1101/gad.439107, found no canonical repeats at the fusion point of half of the fused telomeres, and at most 12.8
- `referenceRatio`, `referenceLength`: required; they belong to the reference DNA of the assay (the former default of 7000 bp had no source)
- `searchLength` = 10000 is an implementation default
