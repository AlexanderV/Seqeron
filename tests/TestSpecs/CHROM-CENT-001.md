# Test Specification: CHROM-CENT-001

## Test Unit Information
- **ID:** CHROM-CENT-001
- **Area:** Chromosome
- **Canonical Method:** `ChromosomeAnalyzer.FindCentromereCandidates(...)`, `ChromosomeAnalyzer.AnalyzeCentromere(chromosomeName, sequence, windowSize, minAlphaSatelliteContent)`
- **Complexity:** O(n x period) plus alignment of the arrays

## Methods Under Test

| Method | Class | Type | Deep Test |
|--------|-------|------|-----------|
| `FindCentromereCandidates(name, seq, parameters)` / `(chromosomes, parameters)` | ChromosomeAnalyzer | Canonical | Yes |
| `AnalyzeCentromere(chrName, seq, windowSize, minAlphaSatelliteContent)` | ChromosomeAnalyzer | Canonical | Yes |

`DetectAlphaSatellite` and `FindCenpBBoxes` are specified in [CHROM-ALPHASAT-001.md](CHROM-ALPHASAT-001.md).

## Test Classification

Sources: Melters et al. 2013 (Genome Biology 14:R10), quarTeT CentroMiner (Lin et al. 2023), Levan et al. 1964, CHM13v2.0
censat track. Rewritten 2026-12 together with the method; IDs of the earlier version are kept where the case still exists.

### Must Tests (Evidence-backed)

| ID | Test Case | Source | Status |
|----|-----------|--------|--------|
| M1, M1b | Empty, null and one-base sequence: `Unknown`, null boundaries, contents 0 | contract | ✅ |
| M2 | Array shorter than `windowSize` is not reported; a sequence of exactly `windowSize` is | CentroMiner `-l` | ✅ |
| M4 | chr22 alpha-satellite island: 8067-37135 of the slice (censat 8066-37143, TRF 8068-13161 and 13167-37135), monomer 171, alpha content > 0.99; mirrored on the reverse strand | CHM13v2.0, TRF 4.09.1 | ✅ |
| M4b | Random sequence: `Unknown` | Melters 2013 | ✅ |
| M4c | Monomers of 1, 2, 6, 20 and 42 bp: `Unknown`, although multiples of 20 and 42 lie in 100-200 bp | Melters 2013 (shortest repeat; minimum monomer length) | ✅ |
| M4d | HSat1A, HSat2, HSat3, beta satellite and transition slices: `Unknown` | CHM13v2.0 censat | ✅ |
| M5, M6 | `Length = End - Start`, boundaries at the array ends | contract | ✅ |
| M7 | Levan class for r = 1, 2, 5, 10 and the mirrored arm | Levan et al. (1964) | ✅ |
| M8 | `IsAcrocentric` iff the class is Acrocentric | contract | ✅ |
| M9 | Regions ordered by family abundance, then by covered bases | Melters 2013 | ✅ |
| M10 | Whole genome: the shared satellite ranks before a larger one that is private to a chromosome | Melters 2013 | ✅ |
| M11 | Families: 90 % identical monomers in any rotation and strand are one, 65 % are two | CentroMiner `-s 0.8` | ✅ |
| M12 | A dimeric higher-order repeat is reported as its monomer | Melters 2013 | ✅ |
| M13 | Arrays are joined over gaps up to `MaxGap` | CentroMiner `-g` | ✅ |
| M14 | Defaults 100 / 200 / 0.8 / 10 / 50000 / 100000 | CentroMiner 1.3.1 | ✅ |
| M15 | 728-bp monomer needs a larger `MaxPeriod` | Melters 2013 | ✅ |

### Should Tests (Recommended)

| ID | Test Case | Status |
|----|-----------|--------|
| S1 | Window sizes up to the array length give the same region | ✅ |
| S2 | `minAlphaSatelliteContent` limits the repeat coverage (12 of 23 kb accepted at 0.5, rejected at 0.55) | ✅ |
| S3 | Lower case gives the same result; U+017F acts like N | ✅ |
| S4 | A satellite of another species has `TandemRepeatContent` 1 and `AlphaSatelliteContent` 0 | ✅ |
| S5 | Invalid parameters throw; `windowSize` 1 terminates | ✅ |

## Test Invariants

1. The result chromosome name equals the input name.
2. `Start` and `End` are both null (then `Length` = 0) or both set (then `Length` = `End - Start`).
3. The type is one of Metacentric, Submetacentric, Subtelocentric, Acrocentric, Telocentric, Unknown.
4. `IsAcrocentric` is true iff the type is Acrocentric.
5. `AlphaSatelliteContent` and `TandemRepeatContent` are in [0, 1].

## Classification Basis

Per Levan A, Fredga K, Sandberg AA (1964) "Nomenclature for centromeric position on chromosomes", Hereditas 52(2):201-220:

| Arms length ratio (q/p) | Classification |
|--------------------------|----------------|
| 1.0 – 1.7               | Metacentric    |
| (1.7) – 3.0             | Submetacentric |
| (3.0) – (7.0)           | Subtelocentric |
| ≥ 7.0                   | Acrocentric    |
| ∞ (p = 0)               | Telocentric    |

Classification uses arm ratio (q/p) where p = short arm, q = long arm, computed from the centromere midpoint position.

**Boundary values per Levan table:** 1.7 → Metacentric, 3.0 → Submetacentric, 7.0 → Acrocentric.

**Implementation note:** Telocentric (p = 0) is handled in code but unreachable through `AnalyzeCentromere`: the midpoint of a region is never at position 0.

## Constants Tests

| Test | Status |
|------|--------|
| AlphaSatelliteConsensus: 171 bp (ENA X07685.1), valid DNA bases only | ✅ |
| AlphaSatelliteMonomerLength == 171 (Willard 1985 / PMC6121732) | ✅ |
| CenpBBoxConsensus == "YTTCGTTGGAARCGGGA", length 17 (Masumoto 1989) | ✅ |

> **2026-12 (B19):** the sections on alpha satellite, HOR and suprachromosomal families below are kept as history,
> including their "Residual" parts: families, nested and variant HORs are covered now.
> The current contracts and tests are in [CHROM-ALPHASAT-001.md](CHROM-ALPHASAT-001.md) and [CHROM-HOR-001.md](CHROM-HOR-001.md):
> detection is by homology of the monomers (not periodicity and AT content), SF1 and SF2 are separated, and an A/B-only
> reference no longer yields SF4 or SF5.

## Alpha-Satellite-Specific Detection (added 2026-06-24)

Tests in `ChromosomeAnalyzer_AlphaSatellite_Tests.cs`. These verify the **alpha-satellite-specific**
methods, distinct from `AnalyzeCentromere`. All expected values are
hand-derived from the synthetic fixtures and the sourced parameters in the Evidence (171-bp tandem
period; AT > 0.50; CENP-B box `YTTCGTTGGAARCGGGA`, Y=C/T, R=A/G).

### Must Tests

| ID | Test Case | Expected (exact) | Source |
|----|-----------|------------------|--------|
| M-ALPHA-1 | Perfect tandem 171-bp AT-rich array detected | IsAlphaSatellite=true; PeriodicityScore=1.0; BestPeriod=171; AtContent=100/171 | 171 bp monomer (PMC6121732) |
| M-ALPHA-2 | Random 4-letter sequence not detected | IsAlphaSatellite=false; PeriodicityScore<0.50 | — |
| M-ALPHA-3 | AT-rich (~0.70) but non-repetitive not detected | AtContent>0.50; PeriodicityScore<0.50; IsAlphaSatellite=false | AT-richness alone insufficient |
| M-ALPHA-4 | GC-rich 16-bp tandem repeat not detected | AtContent=0.0; IsAlphaSatellite=false | not AT-rich, not 171-bp period |
| M-ALPHA-5 | Tandem array, 1 CENP-B box per 171-bp monomer × 10 copies | IsAlphaSatellite=true; BestPeriod=171; CenpBBoxCount=10 | Masumoto 1989 |
| C-ALPHA-1 | Canonical box `CTTCGTTGGAAACGGGA` matches at index 0 | 1 hit at position 0 | Masumoto 1989 |
| C-ALPHA-2 | All four Y/R ambiguity resolutions match | 1 hit each | IUPAC Y=C/T, R=A/G |
| C-ALPHA-3 | Mutating a fixed consensus base prevents a match | 0 hits | exact-match requirement |
| C-ALPHA-4 | A (≠ C/T) in the leading Y position prevents a match | 0 hits | Y ambiguity scope |
| C-ALPHA-5 | Box embedded after 50-bp flank reported at offset 50 | 1 hit at position 50 | 0-based offset contract |

### Edge Cases (alpha-satellite methods)

| Case | Input | Expected | Status |
|------|-------|----------|--------|
| Empty / null sequence | `""` / `null` | DetectAlphaSatellite → no-signal (false, 0,0,0,0); FindCenpBBoxes → empty | ✅ |
| Too short to measure period | 100 bp | DetectAlphaSatellite → BestPeriod=0, PeriodicityScore=0, false | ✅ |
| 16-bp input to FindCenpBBoxes | 16 bp | empty (shorter than 17-bp box) | ✅ |
| Mixed-case input | lower vs upper | identical result | ✅ |

### Residual / out of scope (before the 2026-06-24 HOR fix)
Higher-order repeat (HOR) structure was not modelled; `DetectAlphaSatellite` detects the monomer-level
(171-bp tandem + AT + CENP-B) signal only.

## Higher-Order Repeat (HOR) Structure Detection (added 2026-06-24)

Tests in `ChromosomeAnalyzer_HigherOrderRepeat_Tests.cs`, verifying
`ChromosomeAnalyzer.DetectHigherOrderRepeat(sequence, monomerLength=171)` → `HorResult`. Synthetic
arrays are built over a fixed high-complexity 171-bp background so monomer pairs align gaplessly and
the percent identity equals `(171 − Hamming)/171 × 100`, making all expected values hand-derivable.
HOR copies are exact (100% inter-HOR), distinct monomers within a unit are ≈57.9% identical (disjoint
36+36 scattered substitutions ⇒ symmetric difference 72 ⇒ `(171−72)/171×100`), inside the sourced
50–70% intra-HOR band. Inter-HOR acceptance threshold ≥95% (<5% divergence); period = smallest
qualifying block size. (Sources: McNulty & Sullivan 2018 / PMC6121732; Rosandić 2024 / PMC11050224;
Alkan 2007.)

### Methods Under Test

| Method | Class | Type | Deep Test |
|--------|-------|------|-----------|
| `DetectHigherOrderRepeat(seq, monomerLength=171)` | ChromosomeAnalyzer | Canonical (HOR structure) | Yes |

### Must Tests

| ID | Test Case | Expected (exact) | Source |
|----|-----------|------------------|--------|
| M-HOR-1 | 3-monomer HOR unit repeated 5× (exact copies) | HasHigherOrderStructure=true; MonomersPerUnit=3; HorCopyNumber=5; HorUnitLengthBp=513; MonomerCount=15; MeanInterHorIdentity=100.0; MeanIntraHorIdentity∈(50,70); inter>intra | HOR definition + 50–70%/97–100% identities (PMC6121732); <5% inter-HOR (PMC11050224) |
| M-HOR-2 | 3-monomer HOR — exact mean intra-HOR identity | MeanIntraHorIdentity = mean of the three exact pairwise identities = `(2·99/171 + 99/171)/3×100` ≈ 57.89% | gapless identity = (171−|A△B|)/171 |
| M-HOR-3 | Monomeric array (12 mutually divergent monomers, no pair ≥95%) | HasHigherOrderStructure=false; MonomersPerUnit=1; HorCopyNumber=12; MonomerCount=12; MeanInterHorIdentity=NaN | no period clears the inter-HOR bar |
| M-HOR-4 | Homogeneous single-monomer array (8 identical) | MonomersPerUnit=1; HasHigherOrderStructure=false; HorCopyNumber=8; MeanInterHorIdentity=100.0 | 1-mer array is not a multi-monomer HOR |
| M-HOR-5 | Dimeric HOR unit repeated 6× | HasHigherOrderStructure=true; MonomersPerUnit=2; HorCopyNumber=6; HorUnitLengthBp=342; MeanInterHorIdentity=100.0; inter>intra | period = smallest qualifying k |

### Edge Cases (HOR method)

| Case | Input | Expected | Status |
|------|-------|----------|--------|
| Empty sequence | `""` | (false, 1, 171, 0, 0, NaN, NaN) | ✅ |
| Null sequence | `null` | no-structure; MonomerCount=0 | ✅ |
| Fewer than two monomers | one 171-bp monomer | no-structure; MonomersPerUnit=1; MonomerCount=1 | ✅ |
| Trailing partial monomer | unit×5 + 50 bp | tail ignored; MonomerCount=15; period 3; copy 5 | ✅ |
| Invalid monomer length | `monomerLength=0` | `ArgumentOutOfRangeException` | ✅ |
| Mixed-case input | lower vs upper | identical result | ✅ |

### HOR Invariants

1. **MonomersPerUnit ≥ 1; HasHigherOrderStructure ⇔ MonomersPerUnit ≥ 2** ✅
2. **HorUnitLengthBp = MonomersPerUnit × monomerLength** ✅
3. **HorCopyNumber = ⌊MonomerCount / MonomersPerUnit⌋** ✅
4. **Detected HOR: MeanInterHorIdentity ≥ 95% and > MeanIntraHorIdentity** ✅ (M-HOR-1, M-HOR-5)
5. **Deterministic / case-insensitive** ✅

### Residual after this fix (honest, data-blocked)
**Suprachromosomal-family / specific α-satellite family (J1/J2/W/…) assignment** remains out of scope:
it requires curated reference HOR libraries (chromosome-specific consensus HORs) the library does not
embed. The HOR *structure* (period, copy number, inter-/intra-HOR identity) is detected; the family
*label* is not. Cascading/nested HOR decomposition is likewise out of scope.

## Suprachromosomal-Family (SF) Assignment (added 2026-06-25 — bundled CC0 reference)

Tests in `ChromosomeAnalyzer_SuprachromosomalFamily_Tests.cs`, verifying
`ChromosomeAnalyzer.AssignSuprachromosomalFamily(sequence, reference=null)` → `SuprachromosomalFamilyResult`
and `LoadBundledAlphaSatelliteReference()`. The bundled reference is the three CC0 Dfam consensus
monomers (ALR, ALRa = A-type; ALRb = B-type with CENP-B box at position 126). SF assignment uses the
HOR period (from `DetectHigherOrderRepeat`) + the A/B-box composition of one HOR unit, per the
Shepelev/Alexandrov SF taxonomy (Shepelev 2009; McNulty & Sullivan 2018, PMC6121732).

Period-dependent arrays are built from genuine alpha-satellite monomers (the real Dfam reference
strings, plus, for the period-5 case, mild point variants of the real strings so the HOR detector
resolves five distinct monomers). All A/B and identity assertions trace to the retrieved Dfam
sequences and the sourced A/B rule.

### Methods Under Test

| Method | Class | Type | Deep Test |
|--------|-------|------|-----------|
| `AssignSuprachromosomalFamily(seq, reference=null)` | ChromosomeAnalyzer | Canonical (SF assignment) | Yes |
| `LoadBundledAlphaSatelliteReference()` | ChromosomeAnalyzer | Bundled CC0 loader | Yes |

### Must Tests

| ID | Test Case | Expected (exact) | Source |
|----|-----------|------------------|--------|
| M-SF-1 | Bundled reference loads | 3 monomers: ALR (DF000000029, A), ALRa (DF000000014, A), ALRb (DF000000015, B); lengths 171/172/169 | Dfam CC0 |
| M-SF-2 | ALRb carries the CENP-B box; ALR/ALRa do not | `FindCenpBBoxes(ALRb)` = [126]; `FindCenpBBoxes(ALR)`/`(ALRa)` = empty | Masumoto 1989 + Dfam seqs |
| M-SF-3 | Monomeric A-type array (ALRa ×8) → SF4 | IsAlphaSatellite=true; Family=Sf4; MonomersPerUnit=1; BoxTypePattern=[A] | M1 monomeric A-type (PMC6121732) |
| M-SF-4 | Dimeric A·B array ((ALRa+ALRb) ×6) → {SF1,SF2} | IsAlphaSatellite=true; Family=Sf1OrSf2Dimeric; MonomersPerUnit=2; BoxTypePattern=[A,B] | dimeric J1·J2 / D1·D2 (PMC6121732) |
| M-SF-5 | Pentameric 3B+2A array (W1–W3=B, W4–W5=A; 5 distinct) → SF3 | IsAlphaSatellite=true; Family=Sf3; MonomersPerUnit=5; BoxTypePattern=[B,B,B,A,A] | pentameric W1–W5 (PMC6121732; Waye & Willard 1986) |
| M-SF-6 | Irregular A/B mix, no regular period (R1·R2-like) → SF5 | IsAlphaSatellite=true; Family=Sf5 | R1·R2 irregular (PMC6121732; Shepelev 2009) |
| M-SF-7 | Random non-alpha sequence | IsAlphaSatellite=false; Family=Unknown; BestReferenceName=null | identity gate < 60% |
| M-SF-8 | Existing detectors byte-unchanged | `DetectAlphaSatellite`/`DetectHigherOrderRepeat` results identical before/after on a fixed array | additive-only contract |

### Should Tests

| ID | Test Case | Expected | Status |
|----|-----------|----------|--------|
| S-SF-1 | Caller-supplied reference overrides the bundled set | a single-A-type custom reference types every monomer A; Family follows period | ✅ |
| S-SF-2 | Case insensitivity (lower vs upper) | identical result | ✅ |

### Could Tests

| ID | Test Case | Rationale | Status |
|----|-----------|-----------|--------|
| C-SF-1 | Mean reference identity is in [0,100] and higher for real alpha than random | sanity of the identity score | ✅ |

### Edge Cases (SF method)

| Case | Input | Expected | Status |
|------|-------|----------|--------|
| Empty / null sequence | `""` / `null` | (false, Unknown, 0, empty pattern, null, NaN) | ✅ |
| Shorter than one monomer | 100 bp | not alpha-satellite, Unknown | ✅ |
| Empty caller reference | `reference=[]` | `ArgumentException` | ✅ |

### SF Invariants

1. **IsAlphaSatellite ⇔ at least one monomer ≥ 60% identity to the reference** ✅
2. **Family ≠ Unknown ⇒ IsAlphaSatellite = true** ✅
3. **MonomersPerUnit ≥ 1; BoxTypePattern length = min(period, monomerCount)** ✅
4. **Deterministic / case-insensitive / additive (existing detectors unchanged)** ✅

### Residual after this fix (sharpened — honest, data-blocked)
SF3 (pentameric, period multiple of 5), SF4 (monomeric A-type) and SF5 (irregular A/B) are assigned,
and dimeric arrays are narrowed to {SF1, SF2}. **SF1 vs SF2** (both dimeric, identical A→B box
pattern) and SF3 arrays whose period is not a multiple of 5 (e.g. dodecameric DXZ1) are **not**
resolved from the CC0 reference — they need the SF-resolved consensus monomer library
(J1/J2/D1/D2/W1–W5/M1/R1/R2), which is not CC0/redistributable (only in unlicensed third-party HMM
repos). Callers may pass their own `reference`.

## Review 2026-09 additions (campaign B19)

R-CENT-1 to R-CENT-5 locked the window heuristic that was replaced in 2026-12; they are superseded by M2 and M4 to M7.

| ID | Test Case | Expected (exact) | Source |
|----|-----------|------------------|--------|
| R-CENT-6 | A tiny windowSize terminates; windowSize ≤ 0 throws `ArgumentOutOfRangeException` | Unknown / throws | — |
| R-SF-1 | Period-2 A·A dimer is not SF1/SF2 | Family = Unknown | McNulty & Sullivan 2018 (J1=A·J2=B, D1=B·D2=A) |
| R-SF-2 | Monomeric B-only array | Family = Unknown | SF4 = A-type M1; SF5 = R1/R2 mix |
| R-CENT-7 | Copies of the family monomer between and next to two arrays, on both strands | in the region when 90 % identical, not when 65 % identical; `FamilyLength` counts the arrays only | CentroMiner (BLASTN of the monomers); Melters et al. 2013 (abundance of tandem repeats) |
| R-CENT-8 | 100 dispersed copies of a repeat that also has one short array | its family stays behind the larger satellite; no region of dispersed copies | same |
