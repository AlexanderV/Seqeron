# Test Specification: ONCO-FUSION-003

**Test Unit ID:** ONCO-FUSION-003
**Area:** Oncology
**Algorithm:** Fusion Breakpoint Analysis (junction reading-frame consequence + fusion protein prediction)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23 (review 2026-09, B23)

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Arriba output-files spec (Uhrig et al. 2021) | 3 | https://github.com/suhrig/arriba/wiki/05-Output-files | 2026-06-14 |
| 2 | AGFusion model.py (Murphy & Elemento 2016) | 3 | https://raw.githubusercontent.com/murphycj/AGFusion/master/agfusion/model.py | 2026-06-14 |
| 4 | Arriba v2.5.1 source (annotation.cpp, output_fusions.cpp, annotate_protein_domains.cpp), executed | 3 | https://github.com/suhrig/arriba (commit 02bfd7d) | 2026-12-23 |
| 5 | AGFusion 1.5.0 (model.py, utils.py) with pyensembl 2.47.0 and 2.3.13, executed | 3 | https://pypi.org/project/agfusion/1.5.0/ | 2026-12-23 |
| 6 | GFF3 specification v1.26 (CDS includes start and stop codon) | 1 | https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md | 2026-12-23 |
| 3 | Wikipedia "Reading frame" (Badger & Olsen 1999) | 4 | https://en.wikipedia.org/wiki/Reading_frame | 2026-06-14 |

### 1.2 Key Evidence Points

1. Arriba `reading_frame` ∈ {`in-frame`, `out-of-frame`, `stop-codon`, `.`}; the dot means the peptide could not be predicted (breakpoint not in coding context) — Source 1.
2. Arriba `site` categories: `5'UTR`, `3'UTR`, `UTR`, `CDS`, `exon`, `intron`, `intergenic`; the frame does not require both breakpoints in the CDS: a dot is given "because the breakpoint of the 5' gene does not overlap a coding region", while the 5' 3'UTR gives `stop-codon` and a missing coding part of the 3' gene gives `out-of-frame` — Sources 1 and 4 (ordered rules: Fusion_Gene_Detection.md, section 2.2).
3. AGFusion frame rule: in-frame iff the chimeric CDS keeps the junction at a codon boundary — the per-segment fractional codon parts must complement; otherwise out-of-frame. The decisive quantity is `(5' coding bases − 3' coding-start phase) mod 3` (reading frames are triplets) — Sources 2, 3.
4. AGFusion protein prediction: chimeric CDS = `cds_5prime_prefix + cds_3prime_suffix`, then `translate()` and truncate at the first stop codon `*` — Source 2.
5. AGFusion out-of-frame: trim the CDS to whole codons (`cds[0:3*(len//3)]`) before translation; the 3' partner is read in a shifted frame — Source 2.

### 1.3 Documented Corner Cases

- 5' breakpoint in the 5'UTR, or 5' breakpoint outside the CDS without a coding base before it → unknown (Arriba `.`). 5' breakpoint in the 3'UTR → `stop-codon`. 3' breakpoint in the 3'UTR → out-of-frame. An intron or 5'UTR site of the 3' partner does not prevent a call (Source 4).
- Premature stop in the chimeric ORF → translation truncated at first `*` (AGFusion); Arriba `stop-codon`.
- Out-of-frame fusion → 3' partner read in a frameshifted frame, usually truncated early.

### 1.4 Known Failure Modes / Pitfalls

1. Using gene-level (not CDS-level) lengths for the modulo-3 test gives a wrong frame call — the phase must be the CODING-base count to the breakpoint (Source 2).
2. Forgetting first-stop truncation yields a peptide containing `*` characters (Source 2).

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `AnalyzeBreakpoint(fusion)` | OncologyAnalyzer | Canonical | Classifies the junction: site categories + reading-frame consequence (in/out-of-frame/not-predicted). |
| `PredictFusionProtein(fusion, transcripts)` | OncologyAnalyzer | Canonical | Builds chimeric CDS, translates with the standard genetic code, truncates at first stop. |
| `BuildFusionGeneAnnotation(records, cdsIncludesStopCodon, referenceSequence)` | OncologyAnalyzer | Canonical | Gene models from `GffParser` records (Arriba `read_annotation_gtf`). |
| `ResolveFusionTranscripts(annotation, gene5, bp5, gene3, bp3, options)` | OncologyAnalyzer | Canonical | Isoform pairs, reported pair, frame, peptide, protein. |
| `ResolveFusionTranscripts(annotation, gene5, bp5, strand5, gene3, bp3, strand3, options)` | OncologyAnalyzer | Canonical | The same with given transcribed strands. |
| `ResolveFusionTranscripts(event, run)`, `ResolveFusionTranscripts(row, run)` | OncologyAnalyzer | Canonical | The same for an event or a row of `RunArriba`; order, strands, positions, isoforms and bases come from the event. |
| `LoadProteinDomains`, `GetRetainedProteinDomains`, `AnnotateRetainedProteinDomains` | OncologyAnalyzer | Canonical | Arriba `retained_protein_domains`; the last two with the role of the partner, with its transcribed strand, or for an event or row of `RunArriba`. |
| `IsInFrame(fivePrimeCodingBases, threePrimeStartPhase)` | OncologyAnalyzer | Internal | Reused frame primitive (ONCO-FUSION-001); tested indirectly. |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | The frame call follows the Arriba site table (see the reviews below); it is not restricted to CDS-to-CDS junctions. | Yes | executed Arriba (Source 4) |
| INV-2 | `InFrame` ⇒ `(fivePrimeCodingBases − threePrimeStartPhase) mod 3 == 0`, `fivePrimeCodingBases` ≥ 3 and no known 3' coding part shorter than 3 bases. The converse holds when no site rule applies. | Yes | AGFusion frame rule + triplet reading (Sources 2, 3), `is_in_frame` (Source 4) |
| INV-3 | The predicted peptide contains no internal stop `*`; translation ends at the first stop codon. | Yes | AGFusion translate+truncate (Source 2) |
| INV-4 | The chimeric CDS equals 5' CDS prefix (to breakpoint) ++ 3' CDS suffix (from breakpoint). | Yes | AGFusion concatenation (Source 2) |
| INV-5 | An out-of-frame chimeric CDS is trimmed to a whole number of codons before translation. | Yes | AGFusion out-of-frame branch (Source 2) |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | InFrame phase 0 | b=9, p=0, both breakpoints CDS | ReadingFrame = InFrame | AGFusion frame rule (Source 2); (9−0)%3=0 |
| M2 | InFrame phase 1 | b=10, p=1 | InFrame | (10−1)%3=0 (Source 2) |
| M3 | InFrame phase 2 | b=11, p=2 | InFrame | (11−2)%3=0 (Source 2) |
| M4 | OutOfFrame | b=10, p=0 | OutOfFrame | (10−0)%3=1≠0 (Source 2) |
| M5 | OutOfFrame phase 1 | b=9, p=1 | OutOfFrame | (9−1)%3=2≠0 (Source 2) |
| M6 | Non-CDS breakpoint → NotPredicted | site5=CDS, site3=5'UTR | ReadingFrame = NotPredicted; no frame call | Arriba `.` (Source 1) |
| M7 | Both UTR → NotPredicted | site5=3'UTR, site3=CDS | NotPredicted | Arriba `.` (Source 1) |
| M8 | Predict protein, in-frame, no stop | cds5=`ATGAAA`, cds3=`GATGGT` | peptide = `MKDG`, Effect=InFrame, PrematureStop=false | AGFusion translate (Source 2) |
| M9 | Predict protein, in-frame, premature stop | cds5=`ATGAAA`, cds3=`GATTAAGGT` | peptide = `MKD`, PrematureStop=true | AGFusion translate+truncate (Source 2) |
| M10 | Predict protein, mid-codon junction, 3' frameshifted | cds5=`ATGA`(4, phase 1), cds3=`AAGGT` (phase 0) | chimeric `ATGAAAGGT` → peptide = `MKG`; Effect=**OutOfFrame** ((4−0)%3=1≠0; the 3' gene is read frameshifted under the Arriba 3'-gene-frame model) | Arriba reading_frame (Source 1); AGFusion concat (Source 2) |
| M10b | Predict protein, mid-codon junction, frames compatible | cds5=`ATGA`(4, phase 1), 3' CDS `TAAGGT` sliced at phase 1 → suffix `AAGGT` | chimeric `ATGAAAGGT` → peptide = `MKG`; Effect=**InFrame** ((4−1)%3=0; 3' read in native frame) | Arriba reading_frame (Source 1); AGFusion concat (Source 2) |
| M11 | Predict protein, out-of-frame trims to whole codons | cds5=`ATGAA`(5), cds3=`GATGGT`(6) | chimeric trimmed `ATGAAGATG` → peptide = `MKM`, Effect=OutOfFrame | AGFusion out-of-frame branch (Source 2) |
| M12 | Chimeric CDS composition | cds5=`ATGAAA`, cds3=`GATGGT` | ChimericCds = `ATGAAAGATGGT` | AGFusion concat (Source 2) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Premature stop → ReadingFrame StopCodon | in-frame fusion whose ORF stops before end | StopCodon reported / PrematureStop flag true | Arriba `stop-codon` value |
| S2 | Invalid 3' phase | phase = 3 | ArgumentOutOfRangeException | mirrors IsInFrame validation |
| S3 | Empty 3' CDS suffix → peptide from 5' only | cds3 contributes nothing after offset | peptide = translation of 5' prefix | concat with empty suffix |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Integration with FusionCall | breakpoint analysis consumes a FusionCall's partners | designation partners preserved | API consistency |

---

### 4.4 Isoform resolution and protein domains (B23 WP13)

All expected values are outputs of the executed originals unless noted.

| ID | Test Case | Expected Outcome | Evidence |
|----|-----------|------------------|----------|
| T1 | 523 synthetic fusions (both strands, antisense, non-template bases, overlapping non-coding genes; 160 random, the others chosen to cover isoform choices, in-frame results and location pairs) | sites, reported isoforms, `reading_frame`, domain column identical | Source 4 |
| T2 | 3 210 isoform pairs with transcribed 3' bases | sites, `reading_frame`, `peptide_sequence` identical | Source 4 |
| T3 | 3 246 isoform pairs, 1 256 with coding potential, 99 of the 100 location pairs AGFusion can assign to transcripts with start and stop codon | location classes, coding potential, CDS junctions, effect, CDS and protein identical except the two documented deviations (edge base, last residue), which are checked for their exact size and position | Source 5 |
| T4 | `Breakpoint` / `CdsBreakpoint` fed to `AnalyzeBreakpoint` / `PredictFusionProtein` | same frame / same protein | API contract |
| T5 | EML4-ALK E2, E6, E13, E18, E20 ; A20 | InFrame, 5' coding bases 208 / 667 / 1489 / 2056 / 2242, 3' offset 3172 | Source 4 on Ensembl 116, GRCh38 |
| T6 | EML4-ALK E14, E15, E17 ; A20 | OutOfFrame | Source 4 on Ensembl 116, GRCh38 |
| T7 | the 8 junctions for 3 EML4 x 2 ALK isoforms, annotation only | frame of executed Arriba | Source 4 |
| T8 | ENST00000453137 (5'-incomplete, not marked in the Ensembl GFF3) with reference sequence | `HasStartCodon = false`, OutOfFrame | Source 4 |
| T9 | GTF and GFF3 of the same model, both strands; stop codon split by an intron | same coding bounds and stop codon | Source 6 |
| T10 | incomplete CDS: no whole codons, `cds_end_NF`/`cds_start_NF` on the CDS or on the transcript record, codons read from the reference | no stop codon / no start codon | Source 6 |
| T11 | gene > 3 Mb, malformed GENCODE transcript, exon shared by isoforms, override of the CDS convention | as Arriba `read_annotation_gtf` | Source 4 (source read) |
| T12 | antisense partner; invalid arguments | no pairs, NotPredicted; exceptions | Source 4; contract |
| T13 | 600 synthetic fusions with random directions and strands (225 with the strand of the side, 117 unknown, 258 with the other strand) | sites, isoforms, `reading_frame`, domain column identical; without strands 347 differ | Source 4 (`fusion_transcripts_strands_arriba_oracle.tsv.gz`) |
| T14 | the lines of `fusions.tsv` / `fusions.discarded.tsv` whose strands do not follow from the breakpoints | senses, `transcript_id1`, `transcript_id2`; NotPredicted; the two documented deviations counted | Source 4, whole program (ONCO-FUSION-001, F128) |
| T15 | a 3' gene in sense orientation next to an antisense 5' gene; no isoform fits | `ThreePrimeTranscript` set, `Selected` null; both null | Source 4 |
| D1 | 900 breakpoint pairs on 170 real Pfam entries of 14 fusion genes | `retained_protein_domains` identical (rows with domains > 850) | Source 4 on `protein_domains_hg38_GRCh38_v2.5.1.gff3` |
| D2 | EML4-ALK E13;A20 / E6;A20 | `HELP_motif(100%),WD_domain__G-beta_repeat(25%)\|Protein_kinase_domain(100%)` / `\|Protein_kinase_domain(100%)` | Source 4 |
| D3 | breakpoint on the first / last base of a domain, truncation of the percentage, non-coding gene, antisense, name clean-up, skipped records | as `annotate_retained_protein_domains` / `load_protein_domains` | Source 4 (source read) |
| D4 | transcribed strand forward, reverse, unknown, on both sides of the breakpoint; EML4-ALK with one strand reversed | domains only if it is the strand of the gene, whatever the side | Source 4 (source read; executed for the lines of `fusions.tsv`, ONCO-FUSION-001, F100) |

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- Searched `tests/Seqeron/Seqeron.Genomics.Tests/` for `AnalyzeBreakpoint` / `PredictFusionProtein` — none exist (new unit).
- Sibling fusion fixtures: `OncologyAnalyzer_DetectFusions_Tests.cs` (ONCO-FUSION-001), `OncologyAnalyzer_MatchKnownFusions_Tests.cs` (ONCO-FUSION-002).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M12 | ❌ Missing | New unit; no existing tests. |
| S1–S3 | ❌ Missing | New unit. |
| C1 | ❌ Missing | New unit. |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_AnalyzeBreakpoint_Tests.cs` — all ONCO-FUSION-003 tests.
- **Remove:** none (no prior tests for this unit).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `OncologyAnalyzer_AnalyzeBreakpoint_Tests.cs` | Canonical fixture for ONCO-FUSION-003 | 16 |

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
| 10 | M10 | ❌ Missing | Implemented | ✅ Done |
| 11 | M11 | ❌ Missing | Implemented | ✅ Done |
| 12 | M12 | ❌ Missing | Implemented | ✅ Done |
| 13 | S1 | ❌ Missing | Implemented | ✅ Done |
| 14 | S2 | ❌ Missing | Implemented | ✅ Done |
| 15 | S3 | ❌ Missing | Implemented | ✅ Done |
| 16 | C1 | ❌ Missing | Implemented | ✅ Done |

**Total items:** 16
**✅ Done:** 16 | **⛔ Blocked:** 0 | **Remaining:** must be 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ | AnalyzeBreakpoint_InFramePhase0_InFrame |
| M2 | ✅ | AnalyzeBreakpoint_InFramePhase1_InFrame |
| M3 | ✅ | AnalyzeBreakpoint_InFramePhase2_InFrame |
| M4 | ✅ | AnalyzeBreakpoint_OutOfFrame_OutOfFrame |
| M5 | ✅ | AnalyzeBreakpoint_OutOfFramePhase1_OutOfFrame |
| M6 | ✅ | AnalyzeBreakpoint_ThreePrimeUtr_NotPredicted |
| M7 | ✅ | AnalyzeBreakpoint_FivePrimeUtr_NotPredicted |
| M8 | ✅ | PredictFusionProtein_InFrameNoStop_TranslatesFullPeptide |
| M9 | ✅ | PredictFusionProtein_PrematureStop_TruncatesAtStop |
| M10 | ✅ | PredictFusionProtein_MidCodonJunctionPhaseMismatch_OutOfFrame |
| M10b | ✅ | PredictFusionProtein_MidCodonJunctionPhaseMatch_InFrame |
| M11 | ✅ | PredictFusionProtein_OutOfFrame_TrimsAndShifts |
| M12 | ✅ | PredictFusionProtein_ChimericCds_ConcatenatesPrefixSuffix |
| S1 | ✅ | PredictFusionProtein_PrematureStop_FlagsStopCodon |
| S2 | ✅ | AnalyzeBreakpoint_InvalidPhase_Throws |
| S3 | ✅ | PredictFusionProtein_EmptyThreePrimeSuffix_PeptideFromFivePrime |
| C1 | ✅ | AnalyzeBreakpoint_PreservesPartners |

---

## 6. Assumption Register

**Total assumptions:** 1

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | The caller supplies partner CDS strings and offsets, or the gene models and reference sequence from which `ResolveFusionTranscripts` derives them (no genome/GTF DB in repo); API-shape only, no output change. | PredictFusionProtein, ResolveFusionTranscripts contract |

---

## 7. Open Questions / Decisions

1. None — frame rule, site categories, protein prediction, and first-stop truncation are all fixed by retrieved sources (Arriba spec, AGFusion source).

## Review 2026-12 (B23, F18-F21)
- INV-01 corrected to the Arriba `reading_frame` site table (5'UTR/intergenic -> NotPredicted; 5' 3'UTR -> StopCodon; 3' 3'UTR/intergenic -> OutOfFrame; else codon-phase rule); source: Arriba wiki 05-Output-files + `annotate_protein_domains.cpp`.
- `PredictFusionProtein`: 3' offset >= 3 uses phase = offset mod 3; `StopCodon` effect when the first stop has >= 2 bases in the 5' prefix; `InFrameWithMutation` flag. Oracle: AGFusion `model.py` logic + Biopython translate (cases in the AnalyzeBreakpoint tests).

## Review 2026-12 (B23 WP5)
- INV-01 extended (executed Arriba): < 3 upstream coding bases → OutOfFrame; non-CDS 5' with 0 coding bases → NotPredicted; `FivePrimeStopCodonRetained` → StopCodon; `ThreePrimeCodingBases` < 3 → OutOfFrame; intergenic 3' with a retained gene → phase rule.
- Tests: `OncologyAnalyzer_ArribaFrameOracle_Tests` (192 site-determined + 16 sequence-dependent executed-Arriba vectors, peptide path 100 %), `OncologyAnalyzer_FusionBiopythonCrossCheck_Tests` (150 random CDS pairs vs Biopython), updated fuzz boundary cases (b < 3 → OutOfFrame).

## Review 2026-12 (B23 WP13)
- A1-14, A1-31: section 4.4 added. Tests: `OncologyAnalyzer_FusionTranscripts_Tests`, `OncologyAnalyzer_ArribaProteinDomains_Tests`. Oracle data and drivers: `TestData/Oncology/` (`fusion_transcripts_arriba_agfusion_oracle.tsv.gz`, `eml4_alk_ensembl116_arriba_oracle.tsv.gz`, `arriba_protein_domains_pfam_oracle.tsv.gz`, `gen13.py`, `select13.py`, `harness13.cpp`, `domreal13.cpp`, `agf13.py`, `combine13.py`).
- INV-1 still stated the rule that F19 had replaced; corrected.

## Review 2026-12 (B23 WP19)
- F94, F95: `ResolveFusionTranscripts` with transcript identifiers that several genes use and with unknown reference bases; test `OncologyAnalyzer_ArribaOutput_Tests.ResolveFusionTranscripts_UnknownBasesAndSharedTranscriptIdentifiers_EqualArriba`. The selection of the isoforms, the translation and the site are now the same code as for the output files of Arriba.

## Review 2026-12 (B23 WP25)
- F100: `GetRetainedProteinDomains` and `AnnotateRetainedProteinDomains` with `FusionTranscribedStrand` (case D4). Tests: `GetRetainedProteinDomains_TranscribedStrand_DecidesTheSense`, `AnnotateRetainedProteinDomains_TranscribedStrands_EqualTheColumn`, `OncologyAnalyzer_ArribaOutput_Tests.GetRetainedProteinDomains_WithPredictedStrands_EqualsArriba`.

## Review 2026-12 (B23 WP26)
- F128: `ResolveFusionTranscripts` with `FusionTranscribedStrand` (T13, T14). F129: `FusionTranscriptResolution.ThreePrimeTranscript` (T13, T15). Tests: `ResolveFusionTranscripts_WithTranscribedStrands_EqualsExecutedArriba`, `ResolveFusionTranscripts_StrandAgainstTheSideOfTheBreakpoint_NamesIsoformsWithoutJunction`,
  `OncologyAnalyzer_ArribaOutput_Tests.ResolveFusionTranscripts_WithPredictedStrands_EqualsArriba`. The overload without strands gives the results of before (T1 to T12 unchanged).

## Review 2026-12 (B23 WP28)
- F143: `HasPrematureStop` was true for every stop codon, also for the regular one at the end of the chimeric CDS, and was described as Arriba's `stop-codon`. It now means that the first stop codon is not the last whole codon; Arriba's value is `Effect` = StopCodon (a stop codon before the junction). Three expected values of `OncologyAnalyzer_AnalyzeBreakpoint_Tests`,
  the Biopython comparison and the property test follow the definition; new test `PredictFusionProtein_StopCodon_IsPrematureOnlyBeforeTheLastCodon`. M9 is unchanged: its stop codon is followed by `GGT`.
- F144: `AnalyzeBreakpoint` refuses a site that is no value of `BreakpointSite` (`AnalyzeBreakpoint_UndefinedSite_Throws`).

## Review 2026-12 (B23 WP33)
- F174: `FusionTranscriptPair.FusionCdna`, `RetainedFivePrimeCdna`, `RetainedThreePrimeCdna`. Test `ResolveFusionTranscripts_EveryIsoformPairHasTheCdnaOfExecutedAgFusion`: section `C` of `fusion_transcripts_arriba_agfusion_oracle.tsv.gz`, 3 246 pairs of isoforms. 272 of them have a breakpoint outside of a transcript (no cDNA
  in AGFusion, `null` here). The rest is equal, except for the base at the junction that AGFusion loses when the breakpoint is the first base of an exon of the 5' transcript or the last base of an exon of the 3' transcript; the test adds this base to the value of AGFusion and counts the cases.
  `ResolveFusionTranscripts_WithoutReferenceSequence_HasNoCdna`: contract.

## Review 2026-12 (B23 WP35, A5-2)
- F186 to F188: `ResolveFusionTranscripts`, `GetRetainedProteinDomains` and `AnnotateRetainedProteinDomains` for an event or a row of `RunArriba` (algorithm document 3.4). F189: the comments of the public types say for every position whether it is 0-based or 1-based. New class `OncologyAnalyzer_ArribaEventTranscripts_Tests`; its input are the 31 stored whole-program cases that have both files (1 370 lines).

| Test | Expected value | Covered |
|---|---|---|
| `ResolveFusionTranscripts_ArribaEvent_HasTheSitesStrandsAndIsoformsOfArriba` | columns `strand1/2`, `site1/2`, `transcript_id1/2` of Arriba | all 1 370 lines, the isoforms in the 1 217 lines that have them; twelve combinations of sense, antisense, unknown strand and no gene, with the number of lines, of lines with pairs and of lines with a selected pair |
| `ResolveFusionTranscripts_ArribaEvent_HasTheFrameAndPeptideOfArriba` | `reading_frame`, `peptide_sequence` | 1 217 lines in six classes. Two different frames only where a read differs from the reference (13). In the 48 lines without gap and without another base (`-I`) frame and peptide are equal |
| `ResolveFusionTranscripts_ArribaEvent_HasTheCdnaOfAgFusion` | AGFusion 1.5.0 on the same lines (`arriba_rows_agfusion_oracle.tsv.gz`) | 3 617 pairs of isoforms equal (127 junction bases as in F174), 1 351 with a breakpoint outside of a transcript, 431 on contigs without sequence in the run, 818 of transcripts that pyensembl cannot represent or of cases with `-G`. The overload for gene models gives the same cDNA for the positions of the line, and another one for 3 004 pairs if 1 is subtracted, which is what the positions of the event are |
| `ResolveFusionTranscripts_ArribaEvent_WorkedExample` | the example of the algorithm document, positions counted in the sequences | one event |
| `ResolveFusionTranscripts_ArribaEvent_IntergenicPartnerWithVariantsAtTheBreakpoint` | the peptide behind the junction, translated by hand from the bases of the example | two bases next to the 3' breakpoint differ from the reference and have no position in the transcript of Arriba (`\|aa\|`); the 3' part begins at the breakpoint all the same |
| `ResolveFusionTranscripts_ArribaEvent_InvalidArguments` | contract | null, event of another run, domains of other gene models (all genes, or one of the two), genes without model |
| `ResolveFusionTranscripts_BreakpointsOfStarFusion_GiveItsFusionCds` | `FUSION_CDS` of the executed `fusion_to_coding_region_effect.pl` | the positions of STAR-Fusion are 1-based: 996 pairs equal (745 as they are, 251 after the two rules of the helper: junction base on the edge of a coding segment, stop codon without records), 990 of them different if 1 is subtracted; 103 with a breakpoint on the other strand of the gene (no pairs here) and 15 with a stop codon that lies in the exons only in part are counted |
- `OncologyAnalyzer_ArribaOutput_Tests.GetRetainedProteinDomains_WithPredictedStrands_EqualsArriba`: the column of the 809 lines now also from the overloads for the event and the row. The conversion in the test code (`At`, `AlignedBlocks`) is gone; the overloads for gene models get the 1-based text of the line.
- `OncologyAnalyzer_ArribaOutput_Tests.ResolveFusionTranscripts_WithPredictedStrands_EqualsArriba` (92 lines) is replaced by the first test, which has these lines too, without the exception for non-template bases at the wrong end: the overload for the event names the isoforms of Arriba there. The overload with given strands keeps its oracle `fusion_transcripts_strands_arriba_oracle.tsv.gz`.
- Mutants: 16 in `OncologyAnalyzer.ArribaEventTranscripts.cs`, `ArribaFusionTranscript.cs` and the common part of `ResolveFusionTranscripts`; 14 are found. Two cannot change a result: isoforms for unknown strands (the assembled transcript is `.` then) and the first instead of the last pipe (the bases between two pipes have no position).

## Review 2026-12 (B23 WP36, A4-7)

`ResolveFusionTranscripts` for a call of the STAR-Fusion path (section 3.5 of the algorithm document), and heavy-tier tests with random genes (`RandomFusionGenes`: two contigs of 360 bases, both strands, GTF or GFF3).

| Tests | Invariant | Cases |
|-------|-----------|-------|
| `OncologyArribaProperties.ResolveFusionTranscripts_RandomGenes_KeepTheExonBasesUpToTheBreakpoints`, `GetRetainedProteinDomains_RandomDomains_AddUpToTheWholeDomain` | the transcript is made of the exon bases up to the breakpoints; the two parts of a domain add up | 400, 400 |
| `OncologyStarFusionProperties.PredictStarFusionCodingEffects_RandomBreakpoints_AreTheTwoPartsOfTheCds` | the coding sequence is that of the two parts; the new overload agrees with the one for genes and breakpoints; breakpoints without a strand | 300 |
| `OncologyArribaMetamorphicTests`: `ResolveFusionTranscripts_OppositeStrandOfTheContigs_…`, `ResolveFusionTranscripts_ShiftedCoordinates_…`, `ResolveFusionTranscripts_GenesFromGtfAndGff3_…`, `GetRetainedProteinDomains_OppositeStrandOfTheContigs_…` | reverse-complemented contigs, shifted coordinates and the other file format give the same transcripts and percentages. AGFusion's rule for introns depends on the strand and is left out of the first comparison | random genes |
| `OncologyFusionTranscriptFuzzTests` (6 of its 8 tests; the other two are in ONCO-FUSION-001) | damaged annotation, calls, domain tables and attribute names give a result or the documented exception | 1 000 to 5 000 each |
| `OncologyAnalyzer_FusionTranscripts_Tests.ResolveFusionTranscripts_StopCodonWithoutItsSecondPart_HasNoProtein` (2 cases) | F190: a stop codon with a missing part. Executed pyensembl 2.47.0: `complete` is false, `coding_sequence` raises | failed before the change with an undocumented `ArgumentOutOfRangeException` |
| `BuildFusionGeneAnnotation_StopCodonOfMillionsOfBases_IsIgnoredWithoutMemoryForThem` (same class) | F192: a `stop_codon` record with a wrong end is no codon. By hand; Arriba reads no `stop_codon` records | failed before the change (280 MB for 5 000 000 bases) |

200 000 further damaged annotations were resolved in a run outside the test project: no exception, with the heap limited to 1.5 GB. The first run of this scan, before F192, was killed by the system at 10 GB and does not count; the cause is a `stop_codon` record with the end 2147483647 (seeds 112409 and 115014 of `RandomFusionGenes` with 20 % damaged lines: `OutOfMemoryException` at a limit of 2 GB before the change, 0.3 MB after it).

## Review 2026-12 (B23 WP37, A6-1, A6-2, A6-6)

| Tests (`OncologyAnalyzer_FusionTranscripts_Tests`) | Invariant | Source |
|-------|-----------|-------|
| `ResolveFusionTranscripts_ReadingFrameToTheLastBaseOfTheIsoform_EqualsArriba` (13 cases) | F196: the 3' part is translated up to the last base of the isoform; the closing `*`, the last residue, and the frame when the 3' part is only the stop codon | executed `harness13.cpp`; 10 cases failed before the change |
| `ResolveFusionTranscripts_ReadsWithoutIsoform_LeaveOutTheLastBaseAsArriba` (2 cases) | without a 3' isoform the last base of the reads is not translated | executed `harness13.cpp` |
| `..._EveryIsoformPairHasSiteFrameAndPeptideOfExecutedArriba`, `..._ReportsIsoformsFrameAndDomainsOfExecutedArriba`, `..._WithTranscribedStrands_EqualsExecutedArriba` | the stored values, made again with the corrected driver | 228 peptides, 4 frames of pairs and 2 frames of events changed; the tests failed before the change |
| `FusionTranscripts_WithIndexedFasta_UnknownContigHasNoSequence` | F195: a real `IndexedFasta` as reference of `ResolveFusionTranscripts` and `BuildFusionGeneAnnotation`; an unknown contig is the same as `null` | contract; failed before the change (`KeyNotFoundException`) |
| `ResolveFusionTranscripts_CdsStartsAtTheEndOfTheContig_NeedsThreeBasesForTheStartCodon` (6 cases) | F195: a first coding exon of one or two bases at the end of a contig has no start codon; with three bases it has one | executed `harness13.cpp`; with one or two bases on the reverse strand the original stops. The cases with fewer than three bases failed before the change (`ArgumentException`); those with three bases were added for a mutant that survived |

The callbacks of `PredictStarFusionCodingEffects` and `PredictStarFusionCandidates` (ONCO-FUSION-001) report a `KeyNotFoundException` as the documented `ArgumentException` for an unknown contig: one assertion each in `PredictStarFusionCodingEffects_InvalidArguments_Throw` and `PredictStarFusionCandidates_ReferenceCallbackFails_Throws`.
