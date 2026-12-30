# Test Specification: EPIGEN-BISULF-001

**Test Unit ID:** EPIGEN-BISULF-001
**Area:** Epigenetics
**Algorithm:** Bisulfite Sequencing Analysis (conversion simulation, methylation calling, profile aggregation)
**Status:** ✅ Complete (campaign review B15, 2026-12-23: §8)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Frommer et al. (1992) PNAS 89:1827–1831 | 1 | https://doi.org/10.1073/pnas.89.5.1827 | 2026-06-13 |
| 2 | Krueger & Andrews (2011) Bioinformatics 27:1571–1572 | 1/3 | https://doi.org/10.1093/bioinformatics/btr167 | 2026-06-13 |
| 3 | Bismark User Guide v0.15.0 | 3 | https://www.bioinformatics.babraham.ac.uk/projects/bismark/Bismark_User_Guide_v0.15.0.pdf | 2026-06-13 |
| 4 | Schultz et al. (2012) Trends Genet. 28:583–585 | 1 | https://doi.org/10.1016/j.tig.2012.10.012 | 2026-06-13 |

### 1.2 Key Evidence Points

1. Bisulfite converts unmethylated cytosine → uracil (reads as thymine), but 5-methylcytosine remains nonreactive (stays C) — Frommer et al. (1992).
2. Methylation call: a C remaining at a reference-C position = methylated; a T at that position = unmethylated — Krueger & Andrews (2011).
3. Methylation percentage = 100 × methylated / (methylated + unmethylated); as a fraction = meth/(meth+unmeth) — Bismark User Guide v0.15.0.
4. Weighted methylation level = Σ(methylated reads) / Σ(methylated+unmethylated reads) over a context = Σ(level·coverage)/Σ(coverage) — Schultz et al. (2012).
5. Non-cytosine bases (A,G,T) are unaffected by bisulfite — Frommer et al. (1992).

### 1.3 Documented Corner Cases

- Zero-coverage cytosine: percentage undefined (denominator 0) → excluded from output (Bismark).
- Read bases past the reference end / outside reference are ignored; last reference base cannot start a CpG (Bismark/Krueger).
- A read base that is neither C nor T at a reference-C position is not a valid bisulfite call → excluded (Krueger & Andrews 2011).

### 1.4 Known Failure Modes / Pitfalls

1. Treating the percentage as an unweighted mean of per-site fractions under unequal coverage — Schultz et al. (2012) require the weighted (read-pooled) level.
2. Converting protected (methylated) cytosines — Frommer et al. (1992): 5mC must remain C.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `SimulateBisulfiteConversion(sequence, methylatedPositions)` | EpigeneticsAnalyzer | Canonical | C→T conversion; protected positions stay C; non-C unchanged. |
| `CalculateMethylationFromBisulfite(referenceSequence, bisulfiteReads)` | EpigeneticsAnalyzer | Canonical | Per-CpG level = meth/(meth+unmeth); coverage = valid calls. |
| `GenerateMethylationProfileByLevel(sites, levelCutoff)` | EpigeneticsAnalyzer | Canonical | Per-context weighted methylation (Schultz). |
| `CalculateMethylationFromBisulfite(reference, IEnumerable<BisulfiteRead>, contexts)` | EpigeneticsAnalyzer | Canonical (Bismark) | Every context, both strands; = Bismark `methylation_call`. |
| `SimulateBisulfiteConversion(seq, positions, reverseStrand)` / `(…, nonConversionRate, seed\|random, reverseStrand)` | EpigeneticsAnalyzer | Canonical | Bottom strand G→A; seeded incomplete conversion (contract in the algorithm doc §4.2). |
| `EstimateNonConversionRate(sites)` / `(controlReference, controlReads, contexts)` | EpigeneticsAnalyzer | Canonical (methylpy) | Σ methylated / Σ coverage of an unmethylated control. |
| `SubtractNonConversionRate(profile, rate)` | EpigeneticsAnalyzer | Canonical (Schultz) | Level − rate, clamped at 0. |
| `MergeStrands(sites, includeChg, maxDiscordance[, out discordant])` | EpigeneticsAnalyzer | Canonical (Bismark `coverage2cytosine`) | Pools top/bottom CpG counts. |

<!-- Registry lists CalculateMethylationFromBisulfite(bsSeq, refSeq). The implemented
signature is (referenceSequence, bisulfiteReads): a single converted string cannot yield
per-site coverage, so per-read input is required to compute meth/(meth+unmeth). The
implemented signature is retained as the correct contract; conflict noted in §7. -->

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Conversion output length equals input length | Yes | Frommer 1992 (per-base substitution) |
| INV-2 | Every protected (methylated) cytosine remains `C`/`c`; every non-protected `C`→`T`, `c`→`t` | Yes | Frommer 1992 |
| INV-3 | Non-cytosine bases are returned unchanged | Yes | Frommer 1992 |
| INV-4 | Every reported methylation level ∈ [0,1]; coverage ≥ 1 | Yes | Bismark (meth/(meth+unmeth)) |
| INV-5 | Profile per-context level = Σ(level·coverage)/Σ(coverage) over that context | Yes | Schultz 2012 |
| INV-6 | Sites with zero coverage are excluded from `CalculateMethylationFromBisulfite` output | Yes | Bismark (undefined percentage) |
| INV-7 | Bottom-strand conversion of s = reverse complement of top-strand conversion of revcomp(s) (protected indices mirrored) | Yes | Frommer 1992 (complementary strands) |
| INV-8 | Seeded simulation: one `NextDouble` per unprotected cytosine in index order, escape iff u < rate; escaped set monotone in rate | Yes | Seeding contract (algorithm doc §4.2) |
| INV-9 | Merged unit = pooled counts of the two strands (coverage ≥ 1), unpaired strand keeps its counts | Yes | Bismark `coverage2cytosine --merge_CpG`; Schultz 2012 |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Convert unmethylated, no methylation | `ACGTCGAA`, no protected positions | `ATGTTGAA` (both C → T, rest unchanged) | Frommer 1992 |
| M2 | Convert with one protected C | `ACGTCGAA`, methylated `{1}` | `ACGTTGAA` (C@1 stays C, C@4→T) | Frommer 1992 |
| M3 | Non-cytosine unchanged | `AGTAGT` (no C) | `AGTAGT` (identical) | Frommer 1992 |
| M4 | Lowercase unmethylated c → t | `acgt`, no protected | `atgt` (c@1→t) | Frommer 1992 (case-preserving) |
| M5 | Methylation level half | ref `ACGTACGT`; reads `C`@1 and `T`@1 | site@1 level 0.5, coverage 2 | Bismark % formula |
| M6 | Methylation level zero | ref `ACGTACGT`; read `T`@5 | site@5 level 0.0, coverage 1 | Bismark % formula |
| M7 | Methylation level one | ref `ACGT`; read `C`@1 | site@1 level 1.0, coverage 1 | Bismark % formula |
| M8 | Weighted profile ≠ unweighted | CpG sites (1.0,cov10) and (0.0,cov30) | CpGMethylation = 0.25 | Schultz 2012 |
| M9 | Per-context separation | one CpG (1.0) + one CHG (0.0), equal cov | CpGMethylation 1.0, CHGMethylation 0.0 | Schultz 2012 / Bismark contexts |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Empty conversion input | `""` | `""` | Input validation |
| S2 | Null conversion input | `null` | `""` | Input validation |
| S3 | Zero-coverage site excluded | ref with CpG but no reads covering it | site absent from output | INV-6 / Bismark |
| S4 | Empty profile | no sites | all-zero `MethylationProfile` | Validation |
| S5 | Non-C/T read base ignored | read has `A` at CpG C position | that call not counted | Krueger 2011 |

### 4.2b Campaign-review tests (B15, Evidence rows: Bismark / methylpy oracles)

Class `EpigeneticsAnalyzer_BisulfiteCalling_Tests` (+ MCP tests):

| ID | Test Case | Expected Outcome | Evidence |
|----|-----------|------------------|----------|
| R1 | Both-strand, all-context calls on 300 random genomes | = Bismark v0.24.2 `methylation_call` (perl), 16,364 calls, per (position, strand, context, methylated, coverage) | Krueger & Andrews 2011; Bismark source |
| R2 | Tuple overload | = CpG / top-strand case of R1 | – |
| R3 | Bottom-strand worked example, CHG/CHH + contexts filter, mismatch/N not called, reads outside the reference, huge/negative starts | exact values | Bismark `CT`/`GA` |
| R4 | U+017F in the reference | context shows `ſ`, not `S` (ASCII-only folding) | library convention (`SequenceCase`) |
| R5 | Null reads / null read sequence | thrown eagerly | – |
| R6 | CpG pairing offset +1, CHG +2 (CCG partner is CpG) | holds on the 400-sequence Bismark context corpus | Bismark `CT`/`GA` |
| R7 | `EstimateNonConversionRate` | = methylpy `calculate_non_conversion_rate` on 10 control sets (1e-15); reads overload exact examples; round trip on a simulated control = escape fraction exactly and inside the scipy 99.99 % band | methylpy 1.4.7; Schultz 2012 |
| R8 | `SubtractNonConversionRate` | level − rate clamped at 0 | Schultz 2012 |
| R9 | `MergeStrands` on 60 genomes (incl. `--discordance` 10/25/50) | merged counts and the 106 discordant pairs = Bismark `coverage2cytosine --merge_CpG` (perl) | Bismark source; Schultz 2012 |
| R10 | `MergeStrands` worked examples, CHG option, validation | exact values | – |
| R11 | Bottom-strand conversion, strand symmetry (200 random cases), seeding contract (3 seeds/rates), rate 0/1 and monotonicity, empirical escape counts inside scipy `binom.ppf` 99.99 % bands (0.01 → [148, 257], 0.1 → [1837, 2167] of 20,000), invariants (300 random), simulate→call round trip | exact / banded | Frommer 1992; contract |
| R12 | MCP wrappers delegate (reverse reads, contexts, merge, control sites, seeded simulation) | 7 tests in `Seqeron.Mcp.Annotation.Tests` | – |
| R13 | `DeduplicateBismark[Pairs]`, `DeduplicateBismarkAlignments`, `DeduplicateBismarkPairAlignments` on 256 reads / 201 pairs, directional and non-directional, barcode off / on | every kept flag, analysed / removed / positions / leftover = Bismark v0.24.2 `deduplicate_bismark -s/-p [--barcode]` (perl) | Bismark source |
| R14 | `BismarkMethylationCalls` (single, pairs) | `XM:Z` strings of 4 SAM files = Bismark | Bismark `methylation_call` |
| R15 | `FilterNonConversion[Pairs]`, 11 option sets x SE / PE, report text | removed flags and report = `filter_non_conversion` (perl) | Bismark source |
| R16 | `ConvertBismarkToBedGraph` + `ParseMethylationExtractorOutput`: 13 runs (default / cutoff / `--CX` both file orders / zero-based) + 4 hand-written extractor files | bedGraph, `.cov`, zero.cov text and chromosome order = `bismark2bedGraph` (perl) | Bismark source |
| R17 | `GenerateCytosineReport`, `GenerateDrachReport`: 14 pipeline + 15 edge settings (`--CX`, `--zero_based`, `--ff`, thresholds, `--nome-seq`, `--gc`, `--merge_CpG`, `--discordance`, `--drach`, context summary) | every output line = `coverage2cytosine` (perl) | Bismark source |
| R18 | Hand cases (dedup keys incl. I/S/N, barcode rule, filter modes incl. the 19.95 % rounding, report layouts, validation), `%.6f` tie 1/512 -> 0.195312 | exact values | Bismark source; C `printf` |
| R19 | MCP `deduplicate_bisulfite_alignments`, `filter_non_converted_reads`, `bismark_bedgraph`, `bismark_cytosine_report` delegate | 10 tests in `Seqeron.Mcp.Annotation.Tests` + stdio contract | – |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Read extends past reference | read longer than remaining ref | extra bases ignored | Bismark boundary |
| C2 | Conversion output length invariant | random-shaped input | length unchanged (INV-1) | Property test |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- `tests/Seqeron/Seqeron.Genomics.Tests/Snapshots/EpigeneticsSnapshotTests.cs` has a `BisulfiteConversion_KnownSequence_MatchesSnapshot` snapshot test (shape-only, snapshot-based; not evidence-asserted).
- No dedicated `EpigeneticsAnalyzer_Bisulfite_Tests.cs` exists. The three methods in scope have no exact-value evidence-based unit tests.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ❌ Missing | new |
| M2 | ❌ Missing | new |
| M3 | ❌ Missing | new |
| M4 | ❌ Missing | new |
| M5 | ❌ Missing | new |
| M6 | ❌ Missing | new |
| M7 | ❌ Missing | new |
| M8 | ❌ Missing | new |
| M9 | ❌ Missing | new |
| S1 | ❌ Missing | new |
| S2 | ❌ Missing | new |
| S3 | ❌ Missing | new |
| S4 | ❌ Missing | new |
| S5 | ❌ Missing | new |
| C1 | ❌ Missing | new |
| C2 | ❌ Missing | new |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/EpigeneticsAnalyzer_Bisulfite_Tests.cs` — all evidence-based tests for the three methods.
- **Remove:** none. The existing snapshot test in `EpigeneticsSnapshotTests.cs` is a separate regression-snapshot harness for the whole class and is left untouched.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `EpigeneticsAnalyzer_Bisulfite_Tests.cs` | Canonical evidence-based unit tests | 16 |
| `EpigeneticsSnapshotTests.cs` | Pre-existing snapshot regression (untouched) | unchanged |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented | ✅ Done |
| 6 | M6 | ❌ Missing | Implemented | ✅ Done |
| 7 | M7 | ❌ Missing | Implemented | ✅ Done |
| 8 | M8 | ❌ Missing | Implemented | ✅ Done |
| 9 | M9 | ❌ Missing | Implemented | ✅ Done |
| 10 | S1 | ❌ Missing | Implemented | ✅ Done |
| 11 | S2 | ❌ Missing | Implemented | ✅ Done |
| 12 | S3 | ❌ Missing | Implemented | ✅ Done |
| 13 | S4 | ❌ Missing | Implemented | ✅ Done |
| 14 | S5 | ❌ Missing | Implemented | ✅ Done |
| 15 | C1 | ❌ Missing | Implemented | ✅ Done |
| 16 | C2 | ❌ Missing | Implemented | ✅ Done |

**Total items:** 16 (+ R1–R12 above)
**✅ Done:** 16 | **⛔ Blocked:** 0 | **Remaining:** must be 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | `Convert_UnmethylatedSequence_AllCytosinesBecomeT` |
| M2 | ✅ Covered | `Convert_MethylatedPositionProtected_StaysCytosine` |
| M3 | ✅ Covered | `Convert_NoCytosines_ReturnsUnchanged` |
| M4 | ✅ Covered | `Convert_LowercaseUnmethylated_BecomesLowercaseT` |
| M5 | ✅ Covered | `CalculateMethylation_HalfMethylatedCpG_ReturnsHalf` |
| M6 | ✅ Covered | `CalculateMethylation_AllUnmethylated_ReturnsZero` |
| M7 | ✅ Covered | `CalculateMethylation_FullyMethylated_ReturnsOne` |
| M8 | ✅ Covered | `GenerateProfile_UnequalCoverage_UsesWeightedLevel` |
| M9 | ✅ Covered | `GenerateProfile_SeparatesContexts_ReportsPerContextLevels` |
| S1 | ✅ Covered | `Convert_EmptyInput_ReturnsEmpty` |
| S2 | ✅ Covered | `Convert_NullInput_ReturnsEmpty` |
| S3 | ✅ Covered | `CalculateMethylation_NoReadsCoverSite_SiteExcluded` |
| S4 | ✅ Covered | `GenerateProfile_NoSites_ReturnsZeroProfile` |
| S5 | ✅ Covered | `CalculateMethylation_NonCTReadBase_NotCounted` |
| C1 | ✅ Covered | `CalculateMethylation_ReadPastReferenceEnd_ExtraBasesIgnored` |
| C2 | ✅ Covered | `Convert_AnyInput_PreservesLength` |

---

## 5b. Audit A17 — Bismark read alignment (B15)

| ID | Behaviour | Test (`EpigeneticsAnalyzer_BisulfiteAlignment_Tests`) |
|----|-----------|------|
| A1 | Status, chromosome, position, strand, CIGAR, AS, XS, MAPQ of every read equal Bismark v0.24.2 (nd / d / pbat, 300 reads) | `Alignment_AllReads_EqualsBismarkDecisions` |
| A2 | Strand counts equal the Bismark report; corpus guards (XS reads, MAPQ values, gaps, all strands) | `Alignment_NonDirectional_StrandCountsEqualBismarkReport`, `Alignment_OracleCorpus_ContainsGapsAmbiguityAndAllStrands` |
| A3 | Calls of the chain equal `bismark_methylation_extractor` (nd, d, pbat, trimmed) | `Calling_AfterAlignment_EqualsBismarkMethylationExtractor` |
| A4 | Gapped reads: context from the read-aligned pseudo-genome, one entry per context, CIGAR validation, pairs reject CIGAR | `Calling_GappedReads*`, `GappedRead_*` |
| A5 | OT / OB / CTOT / CTOB and library restrictions, repeat ambiguity, chromosome end (ContextUnavailable), two chromosomes, `--score_min`, names, invalid arguments | `Align_*` |

Committed oracle: `TestData/Epigenetics/bismark_aligner_{genome.fa,reads.fq,oracle.tsv,calls_oracle.tsv,simulate.py}`; the 714-read / 50 kb run (nd, d, pbat) reproduced 714/714 reads and 0 call differences. MCP: `BisulfiteAlignmentToolsTests`.

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Positions are 0-based offsets into the supplied sequence (API convention) | All methods |
| 2 | `SimulateBisulfiteConversion` converts one strand per call (top by default, bottom with `reverseStrand`); there is no two-strand merge | M1–M4 |

---

## 7. Open Questions / Decisions

1. **Registry signature conflict:** the Registry lists `CalculateMethylationFromBisulfite(bsSeq, refSeq)`. The implemented and correct contract is `(referenceSequence, bisulfiteReads)`, because per-site coverage and methylation fraction require per-read input (a single converted string carries no read multiplicity). Decision: retain the implemented signature; record the conflict here.
2. No correctness-affecting assumptions remain; both assumptions are API-shape conventions.

## 8. Campaign review B15 (2026-12-23)

Doable items implemented (no BLOCKED leftovers): bottom strand and all contexts in calling (Bismark oracle), seeded incomplete conversion
with a documented determinism contract, non-conversion-rate estimation from an unmethylated control (methylpy oracle) and subtraction (Schultz),
strand merging (Bismark `coverage2cytosine --merge_CpG` oracle). Oracle data: `TestData/Epigenetics/bismark_bisulfite_oracle.tsv`,
`bismark_merge_oracle.tsv`, `methylpy_non_conversion_oracle.tsv`. Defect fixed: `ToUpperInvariant` in the calling path (context showed `S` for U+017F).

## 9. Audit A16 + A18 (B15)

- A16: `BisulfiteCallingOptions` (5'/3' trimming per mate, overlap removal, minimum base quality), `CalculateMethylationFromBisulfite(..., options)`,
  `CalculateMethylationFromBisulfitePairs`, `ComputeMBias[Pairs]`. Oracle `TestData/Epigenetics/bismark_extractor_oracle.tsv`: Bismark v0.24.2
  `bismark_methylation_extractor`, 240 single- and paired-end cases, 8251 calls (sites and M-bias tables equal). Hand cases: overlap, OB trimming,
  quality filter, invalid input.
- A18: `methylatedConversionRate` (over-conversion). Tests: end points, draw contract, binomial band (scipy), range check.
- Tests: `EpigeneticsAnalyzer_BisulfiteExtraction_Tests`; MCP `SequencingReadToolsTests`.

## 10. Audit R2-A5 (B15): paired-end, local and Bismark options

Oracle: Bismark v0.24.2 + bowtie2 2.5.2 (data under `TestData/Epigenetics`, see the Evidence file). Tests:

- `EpigeneticsAnalyzer_BisulfitePairedAlignment_Tests` (11): `AlignBisulfiteReadPairs` equals Bismark for 359 pairs in the directional / non-directional / PBAT modes (status, chromosome, both positions, strand, CIGARs, AS1/AS2, second-best sum, MAPQ); strand counts; corpus guard; chromosome-end grid (mate 1 `> 0`, mate 2 `>= 0` quirk); methylation calls equal `bismark_methylation_extractor -p` (default, 5'/3' trimming per mate, `--include_overlap`), gapped mates included.
- `EpigeneticsAnalyzer_BisulfiteAlignmentOptions_Tests` (27): `--local` single-end and paired (alignment and calls, 3 library modes each), local corpus guard, `--non_bs_mm` XA/XB, `--ambig_bam` records (single-end, paired), `--un`/`--ambiguous` routing, `--phred64-quals` (single-end, paired, invalid quality), `--score_min` function type per mode, fragment-limit validation.
- `EpigeneticsAnalyzer_BisulfiteAlignment_Tests`: the former "gapped mate in paired calling is rejected" case is replaced by an all-match-CIGAR equality case (the restriction was lifted with the extractor oracle).
- MCP `BisulfiteAlignmentToolsTests` (+6): paired alignment / calling, `-I/-X`, local, phred64, `--non_bs_mm` and routing, invalid arguments; `ToolRegistrationContractTests` lists `align_bisulfite_read_pairs` and `methylation_from_bisulfite_read_pairs`.

## 11. Audit R3-A5 (B15): the Bismark stages after the aligner

Oracle: the Perl scripts of Bismark v0.24.2 run as black boxes (see the Evidence file, "Audit R3-A5"). Data under `TestData/Epigenetics/bismark_postalign_*` (reads, simulator, edge genome / coverage, dedup / XM / filter / bedGraph / cytosine oracles); driver `tools/review/oracles/B15/bismark_postalign_oracle.py`.

- `EpigeneticsAnalyzer_BismarkReports_Tests` (83): dedup against 8 script runs, XM strings, filter (11 option sets, SE and PE, report text), bedGraph / cov (13 runs + 4 hand-written files), `coverage2cytosine` (29 settings on two corpora, every output file line by line), hand cases, option validation, corpus guards, the exact-tie formatting.
- MCP `BismarkReportsToolsTests` (10); `ToolRegistrationContractTests` and `StdioServerContractTests` list the four tools.
- R4-A3 (F157-F159): MCP `bismark_methylation_calls` (XM:Z of reads / pairs / placed reads; equal to the `XM:Z` tags of the Bismark SAM files, `bismark_postalign_xm_oracle.tsv`, 256 reads and 201 pairs), `bismark_methylation_extractor_files` (`ToBismarkCallFiles`; chained into `bismark_bedgraph` `callFiles` equal to the `bismark2bedGraph` runs `se_nd cpg` and `se_nd cx_cpgfirst`) and `add_md_tags` (samtools calmd; the 3 md corpora of `macs3_callvar_oracle`): `BismarkCallsToolsTests` (10 tests) + contract lists. Reachability audit: `FormatHmmRatacNarrowPeak` is `call_hmmratac` `narrowPeak`, `ParseCallVariantPeaks` is the `peaks` text of `call_variants_in_peaks`, `PredictRoadmap15ChromatinState` is `predict_chromatin_state` with method Roadmap15.
- Not offered, with proof: `bismark2bedGraph --counts` (a no-op in the script); `--multicore` (per-read results are independent of it, `bismark` v0.24.2 lines 169/234); `--hisat2`/`--minimap2` (BLOCKED, R3-B1; `--bowtie1` is not an option of Bismark v0.24.2, removed in 0.21.0, R6-A4); R4-A9: `--split_by_chromosome` / `--gzip` of `coverage2cytosine` and the `bismark2bedGraph` file names are provided (`GenerateCytosineReportFiles`, `GenerateDrachReportFiles`, `BismarkBedGraphResult.ToFiles`; `EpigeneticsAnalyzer_BismarkLayout_Tests`, oracle `bismark_c2c_layout_oracle.tsv.gz`: 24 + 5 script runs, every file name and line), `bismark --gzip` only compresses temporary files (no output effect); deviations: colliding sanitised chromosome names and barcode names without `:word` are rejected (the script mixes / reuses a stale `$1`).
- R4-A12 (F153-F155): Perl `sprintf("%.Nf")` / `%.15g` are the shared `Infrastructure/PerlNumberFormat` (`Unit/Infrastructure/PerlNumberFormat_R4A12_Tests`: printf table incl. exact ties, equality with .NET `F`, byte/char `ReverseComplementAcgt` vs the removed code, `StatisticsHelper.Sigmoid`/`LogAddExp` vs the removed inline forms); no Bismark oracle test changed.

## 12. Audit R5-A1 / R5-A2 (B15): main outputs of the Bismark scripts

Oracle: the unmodified Bismark v0.24.2 Perl scripts (`bismark`, `bismark_methylation_extractor`, `bam2nuc`, `bismark_genome_preparation`, `bismark2summary`) and bowtie2 2.5.2 run as black boxes; generators in `tools/review/oracles/B15/bismark_*_oracle.py`, data in `TestData/Epigenetics/bismark_{main,extractor_files,bam2nuc,summary,genome_conversion}_oracle.tsv.gz`.

- `EpigeneticsAnalyzer_BismarkMainOutputs_Tests` (36): SAM line by line and alignment report text for 16 runs (SE / PE; directional, non-directional, PBAT, local, `--old_flag`, `--rg_tag`, `--non_bs_mm`, `XA`/`YS` tags, `--no-dovetail`, `-I/-X`, `--sam-no-hd`; run ids in `bismark_main_oracle.py`), corpus guard, option validation.
- `EpigeneticsAnalyzer_BismarkMainOutputs_Tests` BAM tests (R6-A1, 16): `FormatBismarkBam_EqualsSamtoolsBamOfTheBismarkSam` for 15 runs (the decompressed BAM equals the BAM `samtools view --no-PG -b` made of the real bismark SAM text, `TestData/Bam/bam_samtools_oracle.jsonl.gz`, and decodes to the oracle SAM line by line) and `FormatBismarkBam_WithoutAHeader_IsRefused` (`--sam-no-hd` has no `@SQ` lines). CRAM stays BLOCKED.
- `EpigeneticsAnalyzer_BismarkExtractorFiles_Tests` (63): every output file (per-read files, splitting report, M-bias) of 8 runs x 7-8 option sets (strand-specific, `--comprehensive`, `--merge_non_CpG`, both, `--no_header`, `--ignore*`, `--no_overlap`, `--gzip` bytes), empty run, validation.
- `EpigeneticsAnalyzer_BismarkNucleotideCoverage_Tests`: `nucleotide_stats.txt` and `genomic_nucleotide_frequencies.txt` of 8 `bam2nuc` runs, rows, local-alignment skip, validation.
- `EpigeneticsAnalyzer_BismarkGenomeAndSummary_Tests`: the converted FASTA files and counts of 6 genomes x default / `--single_fasta` / `--slam`; `bismark2summary` table raw and deduplicated; validation.
- MCP `BismarkMainOutputsToolsTests` (8): `format_bismark_sam`, `bismark_alignment_report`, `bismark_methylation_extractor_files` (`perRead`), `bismark_nucleotide_coverage`, `convert_bismark_genome`, `bismark_summary_report` delegation and validation; `ToolRegistrationContractTests` / `StdioServerContractTests` list the five new tools.
- R6-A3 (F206-F211): `EpigeneticsAnalyzer_BismarkYachtNome_Tests` (52: `--yacht` files of 4 SE runs x 6 option sets line by line, `NOMe_filtering` on the real yacht files (16 runs) and 3 synthetic files, our own yacht -> NOMe chain, suitability rule, counting rules, validation); `EpigeneticsAnalyzer_BismarkBedGraphExtras_Tests` (25: `--ucsc`, `--scaffolds`, `--gazillion`, `--ample_memory`, `--buffer_size`, `--remove_spaces` in 20 runs, `GnuVersionCompare` against `sort -k3,3V` on 70 names, rejected inputs); `EpigeneticsAnalyzer_BismarkSlamIcpc_Tests` (58: 14 runs, SAM + report line by line, 27 extractor runs on the SLAM SAM files, corpus guards, `--icpc` names); MCP `BismarkYachtSlamToolsTests` (6). Oracle: Bismark v0.24.2 Perl scripts + bowtie2 2.5.2 + GNU sort 9.4 (`bismark_{yacht_nome,bedgraph_extras,slam}_oracle.tsv.gz`).
- Declared deviations: elapsed time, command line and the aligner option string are caller facts; HTML and PNG outputs are not algorithms; `--scaffolds` input with two chromosome names that are equal under version order (`chr01`, `chr1`) is rejected (the script's order then depends on the read ids that the aggregated calls do not carry).
