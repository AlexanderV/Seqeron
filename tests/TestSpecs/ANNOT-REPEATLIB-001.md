# Test Specification: ANNOT-REPEATLIB-001

**Test Unit ID:** ANNOT-REPEATLIB-001
**Area:** Annotation
**Algorithm:** Repeat-library parsing and library-based repeat annotation (user-supplied Dfam / RepeatMasker consensus library)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-26 (B11 F69, F73, F74, F75, F77)

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | URL | Accessed |
|---|--------|---------------|-----|----------|
| 1 | Dfam release files: `families/README.txt`, `relnotes.txt` §11 (CC0 1.0), `userman.txt` (EMBL fields ID/NM/AC/KW/OS/SQ), `Dfam-RepeatMasker.lib.gz`, head of `Dfam-curated_only-1.embl.gz` | 1 | https://www.dfam.org/releases/current/ | 2026-12-21 |
| 2 | RepeatMasker 4.x source (`RepeatMasker`: `-cutoff` default 225, `%searchRecipes` general search: matrix 20p, gap_init −30, ins/del extension −6/−5, bandwidth 14, minmatch 8/9/11/13; Matrices `20p43g.matrix`) | 2 | https://github.com/rmhubley/RepeatMasker | 2026-12-21 |
| 3 | phrap / cross_match documentation (`-masklevel` default 80: a match is reported only if ≥ (100 − masklevel)% of its bases are outside higher-scoring matches) | 2 | http://www.phrap.org/phredphrap/phrap.html | 2026-12-21 |
| 4 | Smith & Waterman 1981; Gotoh 1982 (canonical `SequenceAligner.LocalAlignAffine`, Biopython 1.88 PairwiseAligner oracle) | 1 | J Mol Biol 147:195; 162:705 | — |
| 5 | NCBI BLAST+ 2.12.0 `blastn` (reference search on the same library) | 2 | apt `ncbi-blast+` | 2026-12-21 |
| 6 | Ensembl REST soft-masked GRCh38 17:43044295..43144295 (RepeatMasker/dust/TRF mask of Ensembl, different library version) | 3 | https://rest.ensembl.org | 2026-12-21 |
| 7 | RepeatMasker 4.1.9 + RMBlast 2.17.1 + TRF 4.09.1 run on the same benchmarks (F73; output tables committed under `docs/Evidence/ANNOT-REPEATLIB-001/repeatmasker/`); F75: Dfam 3.9 FamDB partitions (`https://www.dfam.org/releases/Dfam_3.9/families/FamDB/`, CC0, downloaded on demand by `tools/repeatmasker-oracle/run.sh fetch-dfam`, never committed); F77 (2026-12-26): `RepeatMasker -species human` run on partition 7 (60.3 GB unpacked, deleted afterwards), results in Evidence §7.5 | 1 | https://www.repeatmasker.org | 2026-12-26 |

### 1.2 Key Evidence Points

1. `Dfam-RepeatMasker.lib` is FASTA with headers `>name#Class/Family @species [S:stages]`; Dfam EMBL records carry `ID`, `NM` (name), `AC`, `KW` (class/family), `OS`, `SQ` + sequence lines + `//` — Source 1.
2. Dfam is CC0 1.0 (relnotes §11) but too large to embed (EMBL 4.5 GB, RepeatMasker lib 16 MB gz) → the caller passes a local path; nothing is downloaded by library code — owner decision.
3. RepeatMasker matches a library on both strands ("+" / "C"), scores with affine-gap Smith-Waterman, reports hits ≥ cutoff (225) — Source 2.
4. Overlapping hits are resolved by the cross_match masklevel rule (default 80) — Source 3.

### 1.3 Documented Corner Cases

- Header without `#` → class Unknown; header without `@` → no species; class without `/` → family null.
- EMBL record without `KW` uses `CC Type: / SubType:`; `SQ` block digits and blanks are ignored; leading `CC` licence block skipped.
- Gzip detected by magic bytes (not extension); empty input → empty library; unrecognised text → `FormatException`; record without sequence → `FormatException`.
- A consensus on the reverse strand is reported with strand `-` and library coordinates on the consensus as written.
- Very long consensuses (Dfam up to 33.6 kb) are aligned in slices above `MaxAlignmentCells` and reported as consecutive hits.

### 1.4 Known Failure Modes / Pitfalls

1. Seeding can miss copies diverged beyond ~25% (measured, Evidence file); not RepeatMasker's sensitivity. Measured against real RepeatMasker 4.1.9 (F73, Evidence §7): recall on planted copies 73/90 and 76/90 against RepeatMasker's 88/90 and 88/90; on BRCA1 100 kb Seqeron masks 83.6 % of RepeatMasker's bases at 99.2 % precision; class/family label agrees on 99-100 % of shared bases of the planted data (83.9 % on real DNA). Equivalence is **not** claimed. The C# tests deliberately do not depend on RepeatMasker (the 16 MB library is not committed); the comparison harness is `tools/repeatmasker-oracle/` (Docker image built and run in F74: both targets build, `run.sh compare` reproduces the F73 numbers). F74 (Evidence §7.4): `-s` raises RepeatMasker's recall to 90/90, `-q` lowers it to 86/90 (Seqeron's recall vs RepeatMasker's mask 82-86 % across the modes); default simple-repeat/low-complexity masking changes the BRCA1 comparison by about 0.1 point; `-lib` and `-species` cannot be combined, so the F75/F77 `-species human` comparison uses different family sets (Evidence §7.5): on BRCA1 100 kb Seqeron masks 85.2 % of RepeatMasker-species-human's bases at 96.6 % precision (class/family label agrees on 98.8 % of shared bases; family name 27.7 %); on the planted data RepeatMasker-species-human finds only 14/90 and 11/90 copies because they come from the all-taxa library.
2. Pruning dominated candidates (default on) trades speed for occasional best-subfamily mislabelling (measured).
3. No GC-dependent transition/transversion matrices, no CpG adjustment, no simple-repeat/low-complexity masking, no fragment joining.
4. RepeatMasker `-species <taxon>` (FamDB) and `-lib` are mutually exclusive; a `compare.py --species` run compares RepeatMasker's FamDB family set with Seqeron's 26,292-consensus library, so family-level differences are expected (F75; the `-species human` run is in Evidence §7.5, F77).

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `RepeatLibrary.Load(path)` / `Parse(TextReader)` / `SplitLabel` | RepeatLibrary | Canonical | FASTA + Dfam EMBL, optional gzip |
| `RepeatLibraryAnnotator.AnnotateRepeats(sequence, library \| path, options)` | RepeatLibraryAnnotator | Canonical | seeds → SW-Gotoh → masklevel |
| `annotate_repeats_with_library` | AnnotationTools (MCP) | Wrapper | path validated, file must exist; delegates |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Every hit satisfies `0 ≤ Start < End ≤ |sequence|`, `Score ≥ MinScore`, `PercentIdentity ∈ (0,100]`, `LibraryStart < LibraryEnd ≤ LibraryLength` | Yes | Sources 2, 4 |
| INV-2 | A perfect copy scores `Match × length` with identity 100 and exact coordinates, on either strand | Yes | Source 4 |
| INV-3 | Hits are ordered by start; no kept hit has ≥ MaskLevel% of its bases inside a higher-scoring kept hit | Yes | Source 3 |
| INV-4 | Result equals plain Smith-Waterman-Gotoh score for the same family window (Biopython oracle) | Yes (Evidence run) | Source 4 |

---

## 4. Test Cases

### 4.1 MUST Tests

| ID | Test Case | Expected Outcome | Evidence |
|----|-----------|------------------|----------|
| M1 | FASTA header fields | name, class, family, species; lower-case sequence upper-cased; multi-line joined | Source 1 |
| M2 | No-`#` header / nested family / empty / unknown format / no-sequence record | Unknown class; `DNA` + `TcMar-Tigger`; empty list; `FormatException` ×2 | Source 1 |
| M3 | EMBL record | NM name, AC accession, KW class/family, OS species, sequence from SQ block; `Type/SubType` fallback; no-sequence → `FormatException` | Source 1 |
| M4 | `Load`: plain and gzip (magic bytes) give the same library; missing file → `FileNotFoundException`; empty path → `ArgumentException` | as stated | Owner decision |
| M5 | Exact forward copy | one hit, exact coordinates, score 9 × 150, identity 100, library 0..150 | Sources 2, 4 |
| M6 | Reverse-complement fragment | strand `-`, library coordinates on the consensus as written (20..110) | Source 2 |
| M7 | Diverged copy (6 substitutions + 2-bp deletion) | found, identity 90–97 %, start within ±1 | Source 4 |
| M8 | Two copies on opposite strands | two hits `+`, `-` ordered by start | Source 2 |
| M9 | Random sequence / MinScore above best / lower-case / empty inputs | no hits / no hits / same result / empty | — |
| M10 | Nested consensus | masklevel 80 keeps the longer family, 101 keeps both, 0 keeps one | Source 3 |
| M11 | Long consensus above the cell cap | aligned in slices, ≥ 2 hits, total ≥ 2800 bp, identity 100 | design |
| M12 | Argument validation | `ArgumentNullException` / `ArgumentOutOfRangeException` for null, MinScore 0, SeedLength 13, MaskLevel 102, MinSeedHits 0 | — |
| M13 | MCP `annotate_repeats_with_library` | validates sequence/path/file existence, equals the core result, forwards scoring overrides, reports library size | owner decision |

### 4.2 Evidence (not unit tests)

`docs/Evidence/ANNOT-REPEATLIB-001-Evidence.md`: full Dfam-RepeatMasker.lib (26,292 consensuses) on a 90-copy planted benchmark vs blastn and a Biopython Smith-Waterman oracle; 100 kb Ensembl region vs Ensembl's soft mask.
