# Validation Report: ONCO-FUSION-001 — Fusion Gene Detection

- **Validated:** 2026-06-16   **Area:** Oncology
- **Canonical method(s):** `OncologyAnalyzer.DetectFusions(IEnumerable<FusionCandidate>, FusionDetectionThresholds?)`, `OncologyAnalyzer.IsInFrame(int, int)`, `OncologyAnalyzer.ComputeTotalSupport(FusionCandidate)`
- **Stage A verdict:** PASS on 2026-06-16, superseded (see the re-review at the end)
- **Stage B verdict:** PASS on 2026-06-16, superseded
- **End-state:** ✅ CLEAN after the re-review B23

> The text up to the heading "Re-review B23" is the report of 2026-06-16. The statements that turned out to be wrong are marked **[wrong]**; the file and line numbers are those of that date (the code is now in `OncologyAnalyzer.Fusions.cs`).

## Scope

ONCO-FUSION-001 is a candidate gene-fusion *caller*: it consumes already-grouped breakpoint
candidates with per-class supporting-read counts (Arriba schema: split_reads1, split_reads2,
discordant_mates) and applies the STAR-Fusion minimum-support decision rule to report passing
fusions, ordered by abundance, with a codon-phase reading-frame annotation. Raw-BAM chimeric-read
extraction is explicitly out of scope (separate unit). **[outdated]** `ReadArribaChimericAlignments` and `ReadStarChimericJunctions` read the output of STAR (F91, F97). This is a deterministic rule, not a
statistical model, so every threshold and formula has an exact sourced expected value.

## Stage A — Description

### Sources opened this session (live fetches)

1. **STAR-Fusion driver source** (raw GitHub, fetched 2026-06-16) — quoted the actual variable
   assignments and help text:
   - `my $MIN_JUNCTION_READS = 1;` — "minimum number of junction-spanning reads required."
   - `my $MIN_SUM_FRAGS = 2; # requires at least one junction read, else see min_spanning_frags_only`
     — "minimum fusion support = ( # junction_reads + # spanning_frags )".
   - `my $MIN_SPANNING_FRAGS_ONLY = 5;` — "minimum number of rna-seq fragments required as fusion
     evidence if there are no junction reads".
   - `my $MIN_FFPM = 0.1;` (abundance filter; not part of the count rule under test).
   URL: https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion/master/STAR-Fusion
2. **Arriba output-file wiki** (fetched 2026-06-16) — confirmed verbatim:
   - split_reads1/2 = "number of supporting split fragments with an anchor in gene1 or gene2";
     anchor = "the gene to which the longer segment of the split read aligns".
   - discordant_mates = "pairs (fragments) of discordant mates (a.k.a. spanning reads or bridge
     reads) supporting the fusion".
   - **Total supporting reads** = "summing up the reads given in the columns split_reads1,
     split_reads2, discordant_mates" (+ filters; the unit sums the three primary classes).
   - reading_frame values: in-frame / out-of-frame / stop-codon / "." .
   URL: https://github.com/suhrig/arriba/wiki/05-Output-files
3. **Wikipedia "Reading frame"** (fetched 2026-06-16) — "There are three reading frames … each
   beginning from a different nucleotide in a triplet"; frame is determined by start position
   modulo 3. URL: https://en.wikipedia.org/wiki/Reading_frame
4. **In-frame fusion definition** (WebSearch 2026-06-16, Genomics England + SnapGene) — confirmed
   the exon-phase rule: "if one exon finishes after the second letter of a triplet (end phase 2),
   the next one should start with the third letter (start phase 2)", and that a productive fusion
   requires the 5' partner coding length mod 3 to be compatible with the 3' partner's phase.

### Formula check

- **Total support** = `split1 + split2 + discordant` — matches Arriba spec exactly.
- **Detection rule:** report iff `gene5p ≠ gene3p` AND
  (junctionReads ≥ MIN_JUNCTION_READS=1 ⇒ totalSupport ≥ MIN_SUM_FRAGS=2)
  OR (junctionReads = 0 ⇒ discordant ≥ MIN_SPANNING_FRAGS_ONLY=5) — matches STAR-Fusion defaults
  1 / 2 / 5 exactly. **[wrong]** The conditions are joined by AND; see the re-review.
- **In-frame:** `(fivePrimeCodingBases − threePrimeStartPhase) mod 3 == 0`, i.e.
  `5pBases mod 3 == 3pPhase` — the standard modulo-3 / exon-phase rule. Correct.

### Edge-case semantics (all sourced)

- Spanning-only (0 junction reads) requires ≥5 discordant (STAR-Fusion); 4 is filtered. **[wrong at the defaults]** It is dropped whatever the number.
- junction=1 but total=1 (<2) → rejected (STAR-Fusion min_sum_frags).
- gene5p == gene3p → not a fusion (Registry invariant + nomenclature).
- Unknown coding phase (−1) → ReadingFrame=Unknown (never guessed).

### Independent cross-check (exact numbers, hand-computed from sourced rules)

| Candidate | split1 | split2 | disc | junc | total | rule | Expected |
|-----------|--------|--------|------|------|-------|------|----------|
| EML4-ALK | 3 | 2 | 4 | 5 | 9 | junc≥1 ∧ 9≥2 | DETECTED |
| CD74-ROS1 | 0 | 0 | 5 | 0 | 5 | 5≥5 | DETECTED **[wrong at the defaults: REJECTED, 0 < 1 junction read]** |
| NCOA4-RET | 0 | 0 | 4 | 0 | 4 | 4<5 | REJECTED |
| KIF5B-RET | 1 | 0 | 0 | 1 | 1 | junc≥1 ∧ 1<2 | REJECTED |
| TMPRSS2-ERG | 1 | 0 | 1 | 1 | 2 | junc≥1 ∧ 2≥2 | DETECTED |
| ALK-ALK | 5 | 5 | 5 | 10 | 15 | gene5p==gene3p | REJECTED |

Reading-frame: (300,0)→0→in-frame; (301,0)→1→out; (302,0)→2→out; (301,1)→0→in. Gene partner
orders (EML4/BCR/TMPRSS2/CD74/KIF5B/NCOA4 = 5'; ALK/ABL1/ERG/ROS1/RET = 3' kinase) confirmed
biologically correct by literature.

### Findings / divergences

None substantive. The unit honestly documents two assumptions (candidate-level counts rather
than raw BAM; codon-phase in-frame test does not scan for premature stop codons — Arriba's
"stop-codon" value is out of scope, requiring transcript reconstruction **[outdated]**, F17 and F93). Both are source-grounded
and explicitly recorded. Stage A PASS.

## Stage B — Implementation

### Code path reviewed

`src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.cs`:
- `FusionCandidate` record struct (L3384) and `FusionDetectionThresholds` (L3399) with explicit
  parameterless ctor restoring the 1/2/5 defaults (guards against `default(T)` zeroing thresholds).
- `ComputeTotalSupport` (L3447) = `SplitReads5Prime + SplitReads3Prime + DiscordantMates`.
- `IsInFrame` (L3464): validates `fivePrimeCodingBases ≥ 0` and `phase ∈ {0,1,2}`
  (ArgumentOutOfRangeException otherwise); returns `(5p − phase) % 3 == 0`.
- `DetectFusions` (L3503): null-guards input; per candidate rejects negative counts
  (ArgumentException), skips same-gene (case-insensitive), applies the branch rule, resolves frame,
  and returns ordered by descending TotalSupport with (Gene5Prime, Gene3Prime) ordinal tie-break.
- `ResolveReadingFrame` (L3557): returns Unknown when phase fields are unset/invalid.

### Formula realised correctly?

Yes **[wrong]**. The detection branch `junctionReads >= MinJunctionReads ? totalSupport >= MinSumFrags :
discordant >= MinSpanningFragsOnly` exactly implements STAR-Fusion's two-regime rule under the
defaults. Total support and the in-frame modulo-3 test match the sourced formulae.

### Cross-verification table recomputed vs code

Every row of the table above reproduces under the actual code (confirmed by the passing tests
M1–M6, M11 ordering `{9,5,2}`, and frame cases). No value traces to "what the code returns" — each
is derived from STAR-Fusion 1/2/5, the Arriba sum, or modulo-3.

### Variant/delegate consistency

`ComputeTotalSupport` is reused inside `DetectFusions`; `ResolveReadingFrame` delegates to the same
`IsInFrame` (also reused by ONCO-FUSION-003's frame logic). Consistent.

### Test quality audit (HARD gate)

- **Sourced, not code-echoes:** M3 (4<5→REJECTED) and M4 (junc=1,total=1<2→REJECTED) would FAIL a
  naive implementation that merely sums reads or lacks the spanning-only branch — they encode the
  threshold rule, not the output. M1/M2/M5/M7 assert exact TotalSupport (9/5/2/9) from the Arriba
  sum. M8–M10/S4 assert exact modulo-3 outcomes.
- **No green-washing:** all assertions are exact (`Has.Count.EqualTo`, `Is.EqualTo(new[]{9,5,2})`,
  `Is.Empty`, `Is.True/False`); no Greater/AtLeast/ranges, no widened tolerances, no skips.
- **Coverage:** all three public methods exercised; branches covered — junction-pass, spanning-pass,
  spanning-fail, sum-fail, same-gene, ordering, both frame outcomes, Unknown frame, custom threshold
  (S1), both boundaries (S2 =5, S3 =2); error cases null (M12), negative count (M13), empty (M14),
  invalid IsInFrame args (C1: negative bases, phase=3). 19 tests, no gaps vs TestSpec §4.
- **Honest green:** full unfiltered suite = **Failed: 0, Passed: 6644**; `dotnet build` 0 errors
  (4 pre-existing warnings unrelated to this unit, none in changed files — no files changed).

### Findings / defects

None. No code or test change was required.

## Verdict & follow-ups

- **Stage A: PASS.** Description matches STAR-Fusion (1/2/5), Arriba (total-support sum, anchor,
  discordant definition) and the modulo-3 reading frame, all re-fetched live this session.
- **Stage B: PASS.** Implementation faithfully realises the rule; tests assert exact sourced values,
  cover every method/branch/edge, and the full suite is green.
- **Test-quality gate: PASS.**
- **End-state: ✅ CLEAN** — no defect found; algorithm fully functional.
- Note (not a defect): premature-stop-codon ("stop-codon" reading_frame) detection is deliberately
  deferred to the transcript-reconstruction unit (ONCO-FUSION-003); documented as an assumption. **[outdated]** `DetectFusions` returns `StopCodon`, and `RunArriba` assembles the transcript from the reads (F93).

## Re-review B23 (2026-12-23) — supersedes the 2026-06-16 verdicts

Finding numbers refer to `docs/Validation/review-2026-09/B23.md`; sources and oracle sizes are in `docs/Evidence/ONCO-FUSION-001-Evidence.md`.

- Stage A: ❌ → fixed. The "junction ≥ 1 ⇒ total ≥ 2, else spanning ≥ 5" rule above is not what STAR-Fusion does: the driver passes `--min_junction_reads 1`, so a candidate without junction reads is always dropped at the defaults, and the floor of 5 acts only when `MinJunctionReads = 0`. **The row CD74–ROS1 (0, 0, 5) "DETECTED" above is therefore wrong at default settings.** Ordering is by score (4J + S, halved for a non-reference splice), not by total support.
- Stage B: ❌ → fixed. `DetectFusions` now follows the STAR-Fusion driver from end to end: sort, merge neighbouring non-reference splices, support filter, best isoform per breakpoint, read-assignment EM, minor-isoform removal, paralog (blast) filter, promiscuity, FFPM, annotation filter, RT-artifact filter, minimum FFPM (F15–F17, F22–F33). The original Perl subs were executed on random candidate sets and the ordered outputs, with scores, are locked in tests.
- Reading frame: the peptide decides when it is given (`is_in_frame`, F17). Without a peptide the site table and the numbers of coding bases are tested first and the modulo-3 rule last, also when no site is known (F34, F55; ordered rules in `Fusion_Gene_Detection.md` 2.2). The compiled Arriba code was executed on 11 994 synthetic fusions (`gen5.py`, seeds 3 to 5).
- The Arriba event, read and coverage filters are available as separate methods (F42–F54) and, since round 2, as the whole program `RunArriba` (F92, next section); the triage table is `Fusion_Gene_Detection.md` 5.5.
- Default behaviour of `DetectFusions` changed: non-reference splices with fewer than 3 junction reads, candidates with S = 0 and no large-anchor information, and HLA / IG–IG / chrM pairs, are dropped, as in the tool. Paralog, FFPM and gene-span rules act only when their data are given; `PredictStarFusionCandidates` (F97) takes FFPM and spans from the junction file and the gene models.
- Audit round 2 (WP16):
  - Read counts whose sum exceeds `int` raise an `ArgumentException` that names the pair; before, the sum became negative and the call was dropped silently (F81).
  - A gene without a stored span raises an `ArgumentException` when the promiscuity or paralog rule needs the span; `Gene_overlap_check.pm` aborts there too. Before, the gene was left out of the locus count, so that a promiscuous partner passed, or counted as not overlapping (F80).
  - `default(FusionFilterOptions)` counts as "no options given"; before, it switched off almost every filter. `default(FusionDetectionThresholds)` stays 0 / 0 / 0 (F82).
  - Every call carries its candidate, so the table `fusion_predictions.tsv` can be written from the calls alone; compared with the table that the original scripts wrote for 12 random inputs (F84).
  - The generators and harnesses of all stored oracles run from the repository (`tests/Seqeron/Seqeron.Genomics.Tests/TestData/Oncology/README.md`, F85).

## Rounds 2 to 4 of the B23 review (2026-12-24 to 2026-12-26)

Finding numbers refer to `docs/Validation/review-2026-09/B23.md`, which has the numbers of cases and mutants of every package.

| Added or corrected | Findings | Evidence: executed originals against the library |
|---|---|---|
| Last three stages of Arriba: genomic support, confidence, mismappers | F58–F60 (WP12) | Compiled Arriba v2.5.1, 5 103 cases, 0 differences |
| The stages share one state: read lists of merged duplications, exonic reads, soft-masked bases | F73–F78 (WP15) | 700 cases in the order of `main()`, 8 627 489 values; before 244 971 (upper case) to 2 401 228 of them differed, now 0 |
| `find_fusions` and everything before it; `ReadArribaChimericAlignments`; `RunArriba` from SAM records to the list of events | F87–F92 (WP17, WP18) | 9 000 cases with 34 074 134 values and 6 001 whole runs with 33 204 303 values, 0 differences |
| `fusions.tsv`, `fusions.discarded.tsv`, tags, fusion transcript and peptide from the reads | F93–F96 (WP19) | 1 800 whole runs, 8 113 801 values, 0 differences |
| STAR-Fusion from `Chimeric.out.junction` to the candidates; score of candidates without junction reads | F97–F99 (WP20) | Unmodified Perl scripts, 3 999 cases, 6 202 449 values, 0 differences |
| Strand of a partner, isoform and domains by the predicted strand | F100–F102, F128–F131 (WP25, WP26) | 3 300 whole runs with 16 169 224 values; 1 500 after the refactoring, 0 differences |
| Limits of the mismatch filter, transcripts above 3 Mb, order of contigs, attribute names | F139–F145 (WP28) | 1 750 whole runs, 6 668 309 values: 18 differed in 8 cases; 7 of the cases are F152, one is a tie that `std::sort` leaves open |
| Tables, annotations and coding effects of STAR-Fusion | F146–F151 (WP29) | 2 000 annotation cases, 3 differ (one gene identifier on `chr9` and `9`); 13 107 best and 25 171 single coding effects, 0 differences |
| Repeated and overlapping exons, option `-G`, domain file; `ArribaScripts`; fusions by cell | F152–F158 (WP30) | 460 irregular annotations with 1 779 983 values and 300 cases of each script, 0 differences |
| Second use of the alignments of a reader is refused; checked limits of the virus table; abridged table by cell; columns of the Pfam table as Perl counts them | F173, F175, F177, F178 (WP33) | 16 stored cases of `starF_partition_final_by_sc.pl` followed by `column_exclusions.pl` and 10 lines read by `parse_pfam`, 0 differences; the other two are contract |
| Reference sequence from an `IndexedFasta` (unknown contig: `KeyNotFoundException`) in `PredictStarFusionCandidates` and `PredictStarFusionCodingEffects` | F195 (WP37) | Contract: the documented `ArgumentException`; the callback's own exception reached the caller before |

- Not covered: the aligners (STAR, BLAST) with `run_arriba_on_prealigned_bam.sh`, `draw_fusions.R`, FusionInspector, and the figures; BAM and CRAM files are not read. All comparisons but EML4–ALK use generated input, no sequencing data of a tumour.
- Documented deviations: `Fusion_Gene_Detection.md` 5.4 (rows 1 to 23) and 5.5.
- **Verdict after round 4:** Stage A ✅, Stage B ✅ for the scope above. The unit covers both programs from their input files to their result files.
