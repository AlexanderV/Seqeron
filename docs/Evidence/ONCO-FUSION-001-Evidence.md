# Evidence Artifact: ONCO-FUSION-001

**Test Unit ID:** ONCO-FUSION-001
**Algorithm:** Fusion Gene Detection (candidate fusion calling from breakpoint-supporting reads)
**Date Collected:** 2026-06-14

---

## Online Sources

### STAR-Fusion (Haas et al.) — main program source

**URL:** https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion/master/STAR-Fusion
**Accessed:** 2026-06-14 (fetched with WebFetch; the file is the executable `STAR-Fusion` Perl driver)
**Authority rank:** 3 (reference implementation in an established bioinformatics tool)

**Key Extracted Points:**

1. **min_junction_reads default:** the source assigns `my $MIN_JUNCTION_READS = 1;` with help text
   "minimum number of junction-spanning reads required. Default: $MIN_JUNCTION_READS". So the default
   minimum number of junction (split) reads is **1**.
2. **min_sum_frags default:** the source assigns `my $MIN_SUM_FRAGS = 2; # requires at least one junction
   read, else see min_spanning_frags_only below.` Help text: "minimum fusion support = ( # junction_reads
   + # spanning_frags ) Default: $MIN_SUM_FRAGS". So the default minimum total support
   (junction reads + spanning frags) is **2**, and at least one junction read is required to use it.
3. **min_spanning_frags_only default:** `my $MIN_SPANNING_FRAGS_ONLY = 5;` Help text: "minimum number of
   rna-seq fragments required as fusion evidence if there are no junction reads". So when there are
   **zero** junction (split) reads, **5** spanning (discordant) fragments are required. (The junction-read minimum of point 1 applies as
   well: see the review below. At the defaults a candidate without junction reads is dropped.)
4. **min_FFPM default:** `my $MIN_FFPM = 0.1;` (fusion fragments per million RNA-seq fragments) — abundance
   normalization filter; applied when the caller gives the fragment total (`FusionFilterOptions.TotalRnaSeqFragments`).
5. **Support is counted as a sum of two evidence classes:** "fusion support = ( # junction_reads +
   # spanning_frags )" — junction reads (split reads crossing the breakpoint) plus spanning fragments
   (discordant pairs that bracket the breakpoint).

### STAR-Fusion preprint (Haas et al. 2017, bioRxiv) — method description

**URL:** https://www.biorxiv.org/content/10.1101/120295.full.pdf
**Accessed:** 2026-06-14 (WebFetch returned 403 on the PDF; method summary obtained from the Genome
Biology benchmark below and from the WebSearch result snippet quoting the abstract)
**Authority rank:** 1 (peer-reviewed companion); recorded as partially retrievable.

**Key Extracted Points:**

1. **Evidence classes:** STAR-Fusion "identifies discordant and split-read alignments, maps them to
   reference transcript structure annotations, filters to remove likely artifacts, and scores them
   according to the abundance of fusion-supporting reads" (search-result abstract snippet). Confirms the
   two evidence classes (split reads + discordant reads) and count-based support scoring.

### Haas et al. 2019, Genome Biology — fusion-detection benchmark

**URL:** https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1842-9
**Accessed:** 2026-06-14 (WebSearch result page describing the paper)
**Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points:**

1. **Standard evidence model:** the benchmark (23 methods incl. STAR-Fusion, Arriba) confirms fusion
   callers detect fusions from "discordant and split-read alignments" and score by "the abundance of
   fusion-supporting reads", establishing the split-read + discordant-pair + minimum-support paradigm
   used here.

### Arriba — output-file specification (Uhrig et al.)

**URL:** https://github.com/suhrig/arriba/wiki/05-Output-files
**Accessed:** 2026-06-14 (WebFetch of the GitHub wiki page)
**Authority rank:** 3 (reference-implementation documentation)

**Key Extracted Points:**

1. **split_reads1 / split_reads2 (anchor):** "The number of supporting split fragments with an anchor in
   `gene1` or `gene2`, respectively... The gene to which the longer segment of the split read aligns is
   defined as the anchor." So a split read's anchor is the gene the *longer* aligned segment maps to.
2. **discordant_mates:** "This column contains the number of pairs (fragments) of discordant mates (a.k.a.
   spanning reads or bridge reads) supporting the fusion."
3. **Total supporting reads:** "The total number of supporting reads can be obtained by summing up the
   reads given in the columns `split_reads1`, `split_reads2`, `discordant_mates`..." So total support =
   split_reads1 + split_reads2 + discordant_mates.
4. **reading_frame column:** "in-frame" = gene at 3' end fused in correct frame; "out-of-frame" = fused
   out of correct frame; "stop-codon" = a stop codon exists prior to the junction; "." = peptide sequence
   cannot be predicted.

### Arriba paper (Uhrig et al. 2021, Genome Research) — read-evidence definitions

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC7919457/
**Accessed:** 2026-06-14 (WebFetch of the PMC full-text)
**Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points:**

1. **Split read:** "split reads, that is, reads with two segments aligning in a noncontiguous fashion".
2. **Discordant mates:** "discordant mates (also referred to as spanning reads or bridge reads), which are
   paired-end reads originating from the same fragment but with the mates aligning in a nonlinear way."

### Genomics England — gene-fusion reading-frame definition

**URL:** https://www.genomicsengland.co.uk/blog/gene-fusion-reporting
**Accessed:** 2026-06-14 (WebFetch of the blog post)
**Authority rank:** 4 (curated explainer; the codon-phase rule it states is the standard exon-phase
definition, cross-checked against the Wikipedia "Reading frame" primary citations below)

**Key Extracted Points:**

1. **In-frame rule (exon phase):** "if one exon finishes after the second letter of a triplet (having end
   phase 2), the next one should start with the third letter (or have start phase 2)" to preserve the
   protein reading frame.
2. **Out-of-frame rule:** when "the reading frame of the downstream partner is changed after the fusion
   point, the fusion is called 'out-of-frame', and it is unlikely to generate a protein."
3. **Goal of in-frame:** "reading through the fusion sequence would still generate a protein consisting of
   parts of either protein encoded by both fusion partners."

### Wikipedia — "Reading frame" (citing primary references)

**URL:** https://en.wikipedia.org/wiki/Reading_frame
**Accessed:** 2026-06-14 (WebFetch)
**Authority rank:** 4 (used only for the primary citations it carries: Badger & Olsen 1999, Mol Biol
Evol 16(4):512–524; Lodish, Molecular Cell Biology 6th ed. p.121)

**Key Extracted Points:**

1. **Codon triplets:** a reading frame is "a specific choice out of the possible ways to read the sequence
   of nucleotides... as a sequence of triplets."
2. **Three frames / modulo 3:** "There are three reading frames that can be read in this 5′→3′ direction,
   each beginning from a different nucleotide in a triplet" — i.e. frame is determined by the start
   position modulo 3. This grounds the in-frame test: the junction is in-frame iff
   (coding bases contributed by the 5' partner up to the breakpoint) ≡ 0 (mod 3) relative to the 3'
   partner's coding start, so downstream codons stay in phase.

---

## Documented Corner Cases and Failure Modes

### From STAR-Fusion source

1. **No junction reads:** `remove_fusions_with_insufficient_support` drops a candidate below `min_junction_reads = 1` unless
   `fusion_has_junction_reads_exception` lists the pair. With the exception, or with `--min_junction_reads 0`, at least
   `min_spanning_frags_only = 5` discordant fragments are required besides `min_sum_frags`. (Corrected in the review 2026-09;
   the first version said that the junction-read minimum is not applied to such candidates.)
2. **Low supporting read count:** candidates below the support thresholds are not reported (controls the
   false-positive rate from low-evidence chimeras).

### From Arriba paper / output spec

1. **Read-through transcripts:** adjacent same-strand neighboring genes produce read-through chimeras that
   are common false-positive "fusions"; callers flag/remove them. (Edge case to guard via support and
   distinct-gene rules.)
2. **Stop codon before junction:** even when the frame is numerically preserved, a stop codon upstream of
   the junction means the 3' partner is not translated ("stop-codon" reading_frame value).

### From general nomenclature

1. **Same gene on both sides:** a "fusion" of a gene with itself is not a gene fusion (Registry invariant
   gene5p ≠ gene3p); such candidates must be rejected.

---

## Test Datasets

### Dataset: Synthetic breakpoint-evidence candidates (derived from cited thresholds)

**Source:** STAR-Fusion defaults (MIN_JUNCTION_READS=1, MIN_SUM_FRAGS=2, MIN_SPANNING_FRAGS_ONLY=5) +
Arriba total-support definition (split_reads1+split_reads2+discordant_mates). No published per-read raw
table is openly downloadable without an alignment run, so candidate-level support counts are constructed
directly from the cited rules; each expected call below is derived from the threshold rule, not from code.

| Candidate | gene5p | gene3p | split1 | split2 | discordant | Total | Junction(=split1+split2) | Expected |
|-----------|--------|--------|--------|--------|-----------|-------|--------------------------|----------|
| C1 EML4-ALK | EML4 | ALK | 3 | 2 | 4 | 9 | 5 | DETECTED (junc≥1, sum≥2) |
| C2 low-junc | BCR | ABL1 | 1 | 0 | 0 | 1 | 1 | REJECTED (sum=1<2) |
| C3 junc=1,sum=2 | TMPRSS2 | ERG | 1 | 0 | 1 | 2 | 1 | DETECTED (junc≥1, sum=2) |
| C4 spanning-only pass | CD74 | ROS1 | 0 | 0 | 5 | 5 | 0 | REJECTED at the defaults (0 < 1 junction read); DETECTED with `MinJunctionReads` = 0 (span=5≥5) |
| C5 spanning-only fail | NCOA4 | RET | 0 | 0 | 4 | 4 | 0 | REJECTED, also with `MinJunctionReads` = 0 (span=4<5) |
| C6 sum<2 | KIF5B | RET | 1 | 0 | 0 | 1 | 1 | REJECTED (junc≥1 but sum=1<2) |
| C7 same gene | ALK | ALK | 5 | 5 | 5 | 15 | 10 | REJECTED (gene5p==gene3p) |

Note on C2/C6: STAR-Fusion requires BOTH min_junction_reads (≥1) AND min_sum_frags (≥2) when junction
reads are present. C2/C6 with junction=1 and total=1 fail min_sum_frags (1 < 2) → REJECTED. C3 with
junction=1 and total=2 passes both → DETECTED.

### Dataset: Reading-frame phase examples (derived from codon-phase rule)

**Source:** Genomics England exon-phase rule + Wikipedia "Reading frame" (modulo-3). In-frame iff the
number of coding bases the 5' partner contributes before the breakpoint, taken modulo 3, equals the 3'
partner's coding-start phase so codons remain in phase.

| Example | 5' coding bases before breakpoint | 3' coding-start phase | (5pBases - 3pPhase) mod 3 | Reading frame |
|---------|-----------------------------------|-----------------------|---------------------------|---------------|
| F1 | 300 | 0 | 0 | In-frame |
| F2 | 301 | 0 | 1 | Out-of-frame |
| F3 | 302 | 0 | 2 | Out-of-frame |
| F4 | 301 | 1 | 0 | In-frame |

---

## Assumptions

1. **ASSUMPTION: Candidate-level input granularity** — The unit consumes already-grouped breakpoint
   candidates with per-class supporting-read counts (split_reads1, split_reads2, discordant_mates),
   not raw BAM records. (Review 2026-09: this is the input of `DetectFusions` only. `PredictStarFusionCandidates` makes the candidates from `Chimeric.out.junction`, `RunArriba` starts from SAM records.) This mirrors the Arriba output schema (split_reads1/split_reads2/discordant_mates
   columns) and lets the rule-based threshold be tested deterministically. Justification: the formally defined, source-backed decision rule operates on the counts.

2. **ASSUMPTION (without a peptide only): sites and coding-base counts stand for the peptide** — Arriba derives the frame from
   the assembled peptide. When the caller gives it (`FusionCandidate.FusionPeptide`), `is_in_frame` is applied, `stop-codon`
   included. Without it the breakpoint sites and the numbers of coding bases decide, and the phase condition
   ((5pCodingBases - 3pStartPhase) mod 3 == 0) is the last step. A stop codon that the junction itself creates, or a variant in
   the transcript, is visible only in the peptide.

---

## Recommendations for Test Coverage

1. **MUST Test:** A candidate with ≥1 junction read AND total support ≥2 is DETECTED — Evidence:
   STAR-Fusion `MIN_JUNCTION_READS=1`, `MIN_SUM_FRAGS=2`.
2. **MUST Test:** A candidate with 0 junction reads is REJECTED at the defaults; with `MinJunctionReads` = 0 it is DETECTED
   only if discordant fragments ≥5; 4 is rejected — Evidence: STAR-Fusion `MIN_JUNCTION_READS=1`, `MIN_SPANNING_FRAGS_ONLY=5`.
3. **MUST Test:** A candidate with junction=1 but total support=1 (<2) is REJECTED — Evidence:
   `MIN_SUM_FRAGS=2`.
4. **MUST Test:** total support = split_reads1 + split_reads2 + discordant_mates — Evidence: Arriba output
   spec.
5. **MUST Test:** gene5p == gene3p candidate is REJECTED (invariant gene5p ≠ gene3p) — Evidence: Registry
   invariant + fusion nomenclature.
6. **MUST Test:** `IsInFrame` ⇔ (5' coding bases − 3' start phase) mod 3 == 0 — Evidence: exon-phase rule /
   modulo-3 reading frame. The reported frame follows `is_in_frame` and the site rules (review below).
7. **SHOULD Test:** results in the order of the last STAR-Fusion stage (4J + S descending, or J descending after the RT-artifact
   filter) — Rationale: `score_fusion`, `promiscuity_filter.pl`, `filter_likely_RT_artifacts.pl`.
8. **SHOULD Test:** null input → ArgumentNullException; negative counts → ArgumentException — Rationale:
   input validation consistent with sibling OncologyAnalyzer methods.
9. **COULD Test:** custom thresholds override the defaults — Rationale: STAR-Fusion exposes these as CLI
   parameters (`--min_junction_reads`, `--min_sum_frags`, `--min_spanning_frags_only`).

---

## References

1. Haas BJ, Dobin A, Li B, Stransky N, Pochet N, Regev A. (2019). Accuracy assessment of fusion transcript
   detection via read-mapping and de novo fusion transcript assembly-based methods. *Genome Biology*
   20:213. https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1842-9
2. Haas BJ, Dobin A, Stransky N, et al. (2017). STAR-Fusion: Fast and Accurate Fusion Transcript Detection
   from RNA-Seq. *bioRxiv* 120295. https://www.biorxiv.org/content/10.1101/120295
3. STAR-Fusion source (defaults MIN_JUNCTION_READS=1, MIN_SUM_FRAGS=2, MIN_SPANNING_FRAGS_ONLY=5,
   MIN_FFPM=0.1). https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion/master/STAR-Fusion
4. Uhrig S, Ellermann J, Walther T, et al. (2021). Accurate and efficient detection of gene fusions from
   RNA sequencing data. *Genome Research* 31(3):448–460. https://pmc.ncbi.nlm.nih.gov/articles/PMC7919457/
5. Arriba output-file documentation (split_reads1/split_reads2/discordant_mates; reading_frame).
   https://github.com/suhrig/arriba/wiki/05-Output-files
6. Genomics England (2021). Improving how we report gene fusion productivity (in-frame / out-of-frame
   exon-phase rule). https://www.genomicsengland.co.uk/blog/gene-fusion-reporting
7. Wikipedia. Reading frame (citing Badger JH, Olsen GJ. 1999. *Mol Biol Evol* 16(4):512–524; Lodish,
   *Molecular Cell Biology* 6th ed., p.121). https://en.wikipedia.org/wiki/Reading_frame

---

## Change History

- **2026-06-14**: Initial documentation.
- **2026-12**: Review 2026-09 (B23): sections below added; statements above about candidates without junction reads, the frame rule and the order corrected.


---

## Review 2026-09 (B23) — original source code opened and executed

**Opened (raw.githubusercontent.com, neutral User-Agent):** `STAR-Fusion/STAR-Fusion/master/STAR-Fusion` (v1.15.2 driver),
`.../util/STAR-Fusion.filter` (`remove_fusions_with_insufficient_support`, `score_fusion`, `sort_fusions`),
`FusionFilter/FusionFilter/master/util/promiscuity_filter.pl`, `.../util/blast_filter.pl`, `.../blast_and_promiscuity_filter.pl`,
`STAR-Fusion/util/filter_by_min_FFPM.pl`, `util/incorporate_FFPM_into_final_report.pl`;
`suhrig/arriba/master/source/{annotate_protein_domains.cpp, filter_proximal_read_through.cpp, filter_marginal_read_through.cpp,
filter_min_support.cpp, filter_short_anchor.cpp, filter_homologs.cpp, common.hpp, output_fusions.cpp}` and the wiki pages
`05-Output-files`, `07-Command-line-options`, `11-Internal-algorithm`. `AnnotFilterRule.pm` was initially recorded as not obtainable; this was wrong: it is
publicly served at `https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB/AnnotFilterRule.pm` (unversioned, byte-identical to `AnnotFilterRule.Dec152026.pm`, md5 cdc56bb7237c33e40e3dd6a938d9bb80; see F22).

**Findings.** (1) STAR-Fusion.filter applies, in order: `J+S < min_sum` drop; non-ref splice `J < 3` drop; `J < min_J` drop unless
`fusion_has_junction_reads_exception`; `J < 0.5 && S < min_spanning_frags_only` drop. The driver passes `--min_junction_reads 1`, so at defaults
J = 0 never survives; MIN_SPANNING_FRAGS_ONLY = 5 acts only with min_junction_reads = 0. (2) Ranking is `score = 4J + S`, x0.5 for a non-reference
splice. (3) FFPM = sprintf("%.4f", J/N*1e6) + sprintf("%.4f", S/N*1e6), kept if >= 0.1 and only when N > 0. (4) Promiscuity: partners counted over
both orientations; genes with > 10 partners lose pairs below 20 % of the best partner support (`%.1f`), then any remaining promiscuous pair
(re-counted per 100 kb locus when gene spans exist). (5) Arriba reading frame is peptide based (`is_in_frame`); `stop-codon` exists;
`.` when the 5' breakpoint has no coding exon. (6) Arriba `min_support`, `read_through` (-R 10000), `marginal_read_through` as ported.

**Numerical confirmation.** `is_in_frame` copied verbatim into a C++ harness (g++), 69 random peptides: 36 in-frame, 15 out-of-frame, 7 stop-codon,
12 `.`; the Arriba expressions of `is_read_through`, `breakpoint_overlaps_both_genes`, `filter_marginal_read_through` (float constants kept) and
`filter_min_support` / `filter_proximal_read_through` compiled likewise (60 + 50 vectors). The Perl subs of STAR-Fusion.filter / promiscuity_filter.pl
were extracted and executed (perl 5.38) on 60 candidates with three parameter sets (38, 39, 1 survivors). FFPM: perl gives 0.6666 for J=1,S=1,N=3e6
(rounded terms) and 2.5 for J=3,S=2,N=2e6. All vectors are embedded in `OncologyAnalyzer_DetectFusions_Reference_Tests.cs`.

### Audit round 1, WP1 (A1-1, A1-2, A1-5) — F22-F24

- **F22 (A1-2):** `fusion_has_junction_reads_exception` of the live CTAT `AnnotFilterRule.pm` (fetched with a neutral User-Agent) is `^IGH.*--CRLF2$` or `^CRLF2--IGH`. Now built in (`HasJunctionReadsException`); `FusionFilterOptions.JunctionReadsException` is an override (null = built-in).
- **F23 (A1-1):** fifth rule of `remove_fusions_with_insufficient_support`: `$S < 0.5 && $REQUIRE_LDAS && $fusion->{ldas} !~ /YES/i` (driver default `--require_LDAS 1`; `--max_sensitivity` sets 0). Added `FusionCandidate.LargeAnchorSupport` (bool?) and `FusionFilterOptions.RequireLdas` (default true). An absent value is not `YES`, so J>0, S=0 candidates without LDAS are dropped, exactly as the tool; behaviour change for callers that supplied no LDAS.
- **F24 (A1-5):** `select_highest_scoring_fusion_per_breakpoint` (key `brkptA^^^brkptB`) and `sort_fusions` tie-break (`reverse sort`: breakpoints descending, then fusion name, genes ascending; no total-support tie-break) implemented; `FusionCandidate.LeftBreakpoint/RightBreakpoint`, `FusionFilterOptions.SingleFusionPerBreakpoint` (default true).
- **Oracle:** the Perl subs (verbatim from `STAR-Fusion.filter`, perl 5.38.2) with the real `AnnotFilterRule.pm`, including the LDAS column, on 3 x 40 random candidates x 6 parameter sets (18 ordered outputs with scores); C# identical. Locked in `OncologyAnalyzer_DetectFusions_Reference_Tests`.

### Audit round 1, WP2 (A1-3, A1-4, A1-8 order) — F25-F27

Sources opened (neutral User-Agent): `AnnotFilterRule.Dec152026.pm` (data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB, 3534 bytes; the unversioned `AnnotFilterRule.pm` URL returned "404: Not Found" this time, the versioned file is the current release), `FusionFilter/util/filter_by_annotation_rules.pl`, `STAR-Fusion/util/filter_likely_RT_artifacts.pl`, `util/append_breakpoint_junction_info.pl` (dinucleotide `?` when there are no breakpoint reads), the `STAR-Fusion` driver (stage order), `FusionFilter/util/blast_filter.pl` and `promiscuity_filter.pl` (their own sorts), `incorporate_FFPM_into_final_report.pl`, `filter_by_min_FFPM.pl`.
- **F25 (A1-3):** `AnnotFilterRule::examine_fusion_prediction` ported (`ExamineFusionPrediction`): Perl truthiness of `annots`, free-pass substring tags return 0 at once, red-herring list, `chrM:` (case-insensitive) on either breakpoint, `HLA` in the name, `^IG[HKVL]` on both `split(/--/)` genes; reasons joined by `"; "`. `FusionFilterOptions.ApplyAnnotationFilter` (default true, as the STAR-Fusion driver), `FusionCandidate.Annotations`.
- **F26 (A1-4):** `filter_likely_RT_artifacts.pl` ported (`FilterLikelyRtArtifacts`): `reverse sort` by JunctionReadCount, pass conditions, `%failed`/`%passed` semantics; `ApplyRtArtifactFilter` (default true), `FusionCandidate.LeftBreakDinuc/RightBreakDinuc`. Absent dinucleotides: the Perl column always exists (`?` for no junction reads, which fails); the stage is skipped when no candidate carries both, a lone candidate without them is kept.
- **F27 (A1-8 order):** the driver order is STAR-Fusion.filter (sort, support, per-breakpoint, [EM/merge: open]), blast_filter (own sort, paralog), promiscuity_filter (own sort), FFPM column, annotation filter, RT-artifact filter, min_FFPM. `min_FFPM` moved after the annotation/RT filters (it was applied with promiscuity), and the final order is no longer `sort_fusions` but that of the last reordering stage (promiscuity_filter sort 4J+S/name without the non-reference penalty; J descending after the RT filter). Two `blast_filter.pl`/`promiscuity_filter.pl` sorts differ from `sort_fusions` (no 0.5 penalty; blast uses J+S for non-reference splices).
- **Oracle:** the real Perl executed (perl 5.38.2): `examine_fusion_prediction` from the Dec152026 module on 60 random (name, annots, breakpoints) cases (including undef, "0", `chrm:`), the main loop of `filter_likely_RT_artifacts.pl` on 8 x 14 random rows, and the whole chain (STAR-Fusion.filter subs, blast_filter sort, promiscuity subs, FFPM, annotation filter, RT loop, min_FFPM) on 4 x 45 random candidates x 6 parameter sets (24 ordered outputs with FFPM). C# identical. Locked in `OncologyAnalyzer_DetectFusions_Reference_Tests`.
- Remaining for the order to be fully identical to the driver: A1-6 (merge_neighboring_nonref_splice), A1-7 (EM, est_J/est_S and remove_minor_nonref_isoforms), A1-10 (blast alternate-partner logic).

### Audit round 1, WP3 (A1-6, A1-10) — F28-F30

Sources opened (neutral User-Agent, local clones under the review scratchpad): `STAR-Fusion/util/STAR-Fusion.filter` (`main`, `merge_neighboring_nonref_splice`, `fusions_within_range`, `merge_fusions`, `score_fusion`, `sort_fusions`), `FusionFilter/util/blast_filter.pl` (main loop, `examine_seq_similarity`), `FusionFilter/lib/Gene_overlap_check.pm` (`are_genes_overlapping`), `lib/TiedHash.pm` (the `blast_pairs.idx` store), `util/promiscuity_filter.pl` (`reassess_loci_count`).
- **F28 (A1-6):** `merge_neighboring_nonref_splice` / `merge_fusions` ported (`MergeNeighboringNonRefSplice`, `FusionFilterOptions.AggregateNovelJunctionDist` = 5, negative = off). Defect before: neighbouring non-reference splices (same name, both breakpoints within 5) were never aggregated, so each failed `min_novel_junction_support` / the J thresholds on its own share of the reads (repro: two `X--Y` non-reference calls with J = 2 and J = 3 sharing read r2 at chr7:100/103 gave the J = 3 call alone; the tool reports one call with J = 4). The stage sits where `main` puts it (sort, merge, sort, then the support filter), so the support filter now runs on merged counts. New inputs `FusionCandidate.JunctionReadIds` / `SpanningFragmentIds`; J and S of a merged call are the set sizes (spanning ids that are junction reads of either side are dropped), LDAS is taken from the subsumed fusion unless the kept one is YES, the score is recomputed (x0.5), the kept fusion's breakpoints win. Chromosomes are not compared (as in the Perl). Deviation: a candidate without any id set (never the case in the tool, whose columns are mandatory) is not merge-eligible and passes through unchanged; the merged call carries J in `SplitReads5Prime`.
- **F29 (A1-10):** the full `blast_filter.pl` loop (`BlastFilter`): per fusion in blast order, skip all checks when A--B was already approved; else `examine_seq_similarity(A,B)` (pair listed in either order; the caller predicate `ArePartnersParalogs` is consulted in both orders, the existing signature is unchanged); else, for every partner B' recorded earlier for A (`%AtoB`, filtered fusions included) similarity of (B, B') and, for every earlier partner A' of B (`%BtoA`), similarity of (A', A), each exempt when the two genes overlap on the genome (`are_genes_overlapping`: same chromosome, `lendA < rendB` and `rendA > lendB`, from `GeneSpanLookup`; null lookup = `--exclude_loci_overlap_check`). Defect before: only the plain pair predicate on A--B was evaluated, so `A--C` was kept although C is a paralog of B and `A--B` scored higher. Deviation: a gene without a span counts as non-overlapping (the Perl `confess`es). The blast pair table is caller-supplied by design (the tool reads a precomputed `blast_pairs.idx` and never runs BLAST at run time).
- **F30 (oracle correction):** the WP2 oracle evaluated the blast sort scores with `eval "my $junction_score_amplifier ...; my $score ..."`, whose `my` re-declaration left the outer `$score` undefined, so that sort was name-only. Fixed (the `my` is stripped); the WP2 data (24 outputs) regenerates identically, because the blast order is irrelevant without a paralog table. The WP3 oracle uses the corrected extraction.
- **Oracle:** the real Perl subs executed (perl 5.38.2, `TiedHash` replaced by a plain hash, the real `Gene_overlap_check.pm` with a temporary gene_spans file): STAR-Fusion.filter subs through blast_filter.pl's sort and loop to promiscuity (`reassess_loci_count` included) on 30 random sets (8 genes with overlapping/non-overlapping spans, 3-9 pair-table entries, 14-34 candidates with LDAS yes/no/undef, near/far breakpoints, shared read ids) x 6 parameter sets = 180 ordered outputs; C# identical. Hand-sized cases (merge union, distance 5 vs 6, overlap exemption, reversed pair order, five-prime alternate partner) were also run through the oracle. Locked in `OncologyAnalyzer_DetectFusions_MergeBlast_Tests`.
- Remaining for the order to be identical to the driver: A1-7 (EM, `est_J`/`est_S`, `remove_minor_nonref_isoforms`), which sits between the per-breakpoint selection and the blast stage; with it absent the stage order of the implemented stages is the driver's.

### Audit round 1, WP4 (A1-7, A1-8 closed) — F31-F33

Sources opened (neutral User-Agent, local clones under the review scratchpad): `STAR-Fusion/PerlLib/FusionEM.pm` (`run`, `Fusion_transcript`), `STAR-Fusion/util/STAR-Fusion.filter` (`main`, `EM_assign_reads_and_penalize_multimaps`, `remove_minor_nonref_isoforms`, `parse_read_mapping_counts`, `score_fusion`), `FusionFilter/util/blast_filter.pl` and `util/promiscuity_filter.pl` (both read `est_J`/`est_S` in preference to the counts), `STAR-Fusion/util/incorporate_FFPM_into_final_report.pl` (FFPM from `est_J`/`est_S`).
- **F31 (A1-7, EM):** the read-assignment EM was missing, so reads shared by several fusion calls were counted in full by each, inflating J/S, scores, promiscuity and FFPM (repro: three fusions A--B, C--D, E--F sharing reads r2 and f1 -> the tool reports est_J/est_S 2.60/1.45, 1.40/1.30, 2.00/0.25; the code used 3/2, 2/2, 2/1). `RunFusionEm` ports `FusionEM::run`; `est_*` rounded with a sprintf-exact helper. `FusionCall.EstimatedJunctionReads/EstimatedSpanningFragments` added; score, blast/promiscuity sorts and percentages and FFPM use the estimates. Finding: the Perl `parse_read_mapping_counts` result (`%read_mapping_counts`, from the multimap counts of `Chimeric.out.junction`) is handed to `EM_assign_reads_and_penalize_multimaps`, whose comment says "penalize multimapping reads" but whose body never reads it; so there is no multi-mapping input and none was invented.
- **F32 (A1-7, remove_minor_nonref_isoforms):** per fusion name an isoform with est_J < `MinAltPctJunction` (10) % of the dominant est_J was kept (repro: X--Y with 12 and 1 junction reads at two breakpoints: the tool drops the second, est_J 1.00 = 8.3 %). Ported with the exact dominant/else logic and the EM re-run on removal (no re-sort).
- **F33 (rounding; the statement about .NET was wrong, see F151):** `sprintf("%.2f")` on exact binary ties rounds to even (1.125 -> 1.12), and so does .NET. `PerlFixed` reads the text of this format back; the existing FFPM (`%.4f`) and promiscuity percentage (`%.1f`) formatting now use it too (no earlier test value changed).
- **Oracle:** the real `FusionEM.pm` and the verbatim subs of `STAR-Fusion.filter` / `blast_filter.pl` / `promiscuity_filter.pl` / `incorporate_FFPM` executed with perl 5.38.2 (`PERL_HASH_SEED=0`) on 25 random sets (shared reads across fusions, `/1` `/2` suffixed junction reads, EM rounds up to 40+) x 7 parameter sets (min_alt_pct 0.001-50, skip_EM, fragment totals) = 175 outputs (3 died in Perl with "Illegal division by zero" in promiscuity, listed as DIED), est_J/est_S/FFPM compared; C# identical. The oracle's hash order is Perl's; C# visits classes in ordinal order (sums differ by rounding noise only, no output differed). Locked in `OncologyAnalyzer_DetectFusions_ReadAssignmentEm_Tests` (+ 4 hand cases from the same oracle: shared reads, 1.125 tie, minor isoform removal with EM rerun, no ids). The WP3 oracle (no EM) is kept with `ApplyReadAssignmentEm: false`.
- **A1-8 is now closed:** stage order is the driver's end to end: sort, merge, sort, support, per-breakpoint, EM, sort, remove_minor_nonref_isoforms (+EM), blast (own sort), promiscuity, FFPM column, annotation, RT, min_FFPM; the whole chain is verified by the Perl chain oracle (WP3/WP4) except FusionAnnotator itself (annotations are caller input).
- Tests: targeted 1694/0 (Detect/Fusion/Properties/Metamorphic/Combinatorial/AnalyzeBreakpoint/MatchKnown).

### Audit round 1, WP8 (A1-9, A1-11, A1-33) — F42-F46

Sources opened (neutral User-Agent): `suhrig/arriba` v2.5.1 (`02bfd7d`) by `git clone`/`git fetch` (source/: `filter_homologs.cpp`, `filter_mismappers.cpp` (`kmer_to_int`, `make_kmer_index`), `select_best.cpp`, `merge_adjacent_fusions.cpp`, `filter_relative_support.cpp`, `filter_non_coding_neighbors.cpp`, `filter_intragenic_both_exonic.cpp`, `filter_min_support.cpp`, `filter_both_intronic.cpp`, `filter_short_anchor.cpp`, `filter_end_to_end.cpp`, `filter_low_entropy.cpp`, `recover_many_spliced.cpp`, `recover_isoforms.cpp`, `annotation.cpp::get_spliced_distance`, `common.hpp`, `arriba.cpp` (filter order), `options.cpp` (defaults), `documentation/11-Internal-algorithm.md`, `04-Input-files.md`), the release tarball `arriba_v2.5.1.tar.gz` (database/CREDITS, known_fusions_hg38, cytobands_hg38, LICENSE).
- **F42 (A1-9):** the `homologs` filter was missing. `IsArribaHomolog` / `FilterArribaHomologs` ported (see Fusion_Gene_Detection.md 5.5). Oracle: the real `filter_homologs.cpp` + `filter_mismappers.cpp` (index) executed on 43 random gene sets (2 575 events, 1 952 ordered gene pairs of which 92 homologous: planted copies of 40-100 % of the smaller gene, 0-10 % substitutions, N masking, both orientations, strand flags consistent and inconsistent); C# identical on every pair, and the homolog stage removed the same 62 events with identical survivor sets. `DetectFusions` opt-in stage `FusionFilterOptions.ArribaGeneSequence` + `FusionBreakpointGeometry.Gene1Name/Gene2Name`, `FusionCandidate.ArribaEValue`.
- **F43 (A1-33, one-time data check):** the git tree of `suhrig/arriba` (tip `02bfd7d`, 130 files) holds no `database/` content (blacklist, known fusions, protein domains, cytobands, viral FASTA); GitHub REST API 403. The release tarball is reachable and holds them (hg38 blacklist 54.8 MB gz; licence MIT, CREDITS lists the sources). Blacklist filter not implemented (condition "files in the repo" false; embedding 47-159 MB not possible); it is a data-supplied next-WP.
- **F44 (A1-11):** ported `merge_adjacent_fusions`, `estimate_expected_fusions` + `filter_relative_support`, `filter_non_coding_neighbors`, `filter_intragenic_both_exonic`, `filter_min_support` (event level), `filter_both_intronic`, `select_most_supported_breakpoints`, `recover_many_spliced`, `filter_short_anchor`, `recover_isoforms`. The e-value is single precision in Arriba and `supporting_reads() - 2` is an **unsigned** expression (wraps to 4 294 967 295 for one read; `pow(0.02, huge) = 0`): both reproduced, e-values identical bit for bit (`float` bits compared) on every event of the 43 cases (three large cases of 299 / 309 / 715 events reach the empirical branches: location fractions 128 and 142 events, intragenic duplication/inversion 150 + 142, spliced same/different-gene ratio 259 / 195). Per-stage state (filter, split reads, e-value, remaining count) identical after each of the 14 stages. Oracle removal counts over the 43 cases: relative_support 674, merge_adjacent 518, short_anchor 379, select_best 214 + 33, intronic 171, min_support 134, intragenic_exonic 71, homologs 62, non_coding_neighbors 46, end_to_end 7; recovered: many_spliced 102, isoforms 40.
- **F45 (A1-11):** `FilterArribaEndToEnd` (intronic fraction callback; checked against the real `calculate_intronic_fraction`, `IF` lines) and `IsLowEntropyFragment` (real `filter_low_entropy.cpp` on 1 500 random fragments: discordant pairs and split reads with clips, poly-A, short repeats, N, 940 discarded / 560 kept; C++ float/unsigned arithmetic of the thresholds reproduced).
- **F46 (reopens A1-31 / A1-32):** the protein-domain GFF (21.6 MB) and the Mitelman known-fusion list (1 166 lines, 12 KB) are reachable through the tarball; the earlier BLOCKED claims were based on the GitHub tree only. Not acted on (outside WP8): follow-up WP for `annotate_protein_domains` input parsing / embedded known-fusion list.
- Full triage of every Arriba filter: Fusion_Gene_Detection.md 5.5.
- Generator/harness provenance: `TestData/Oncology/{gen8.py,harness8.cpp,combine.py,gen_le.py,harness_le.cpp}` (compile with the htslib `sam.h` stub: only `BAM_C*` macros and `bam_cigar_*`).

### Audit round 1, WP9 (A1-34) — F47-F49

Sources opened (neutral User-Agent; from the WP8 clone of `suhrig/arriba` v2.5.1 `02bfd7d`): `source/filter_duplicates.cpp`, `filter_uninteresting_contigs.cpp`, `filter_inconsistently_clipped.cpp`, `filter_homopolymer.cpp`, `filter_small_insert_size.cpp`, `filter_long_gap.cpp`, `filter_same_gene.cpp`, `filter_hairpin.cpp`, `filter_mismatches.cpp`, `filter_multimappers.cpp`, `annotation.cpp` / `annotation.t.hpp` (`make_annotation_index`, `combine_annotations`, `is_breakpoint_spliced`, `filter_exons_near_splice_site`), `common.hpp` (`alignment_t`, `mates_t`, `fusion_t`), `arriba.cpp` (order and parameters in `main()`: homopolymer 6, small insert 5, mismatch p 0.01, cutoff 0.01).
- **F47 (A1-34, eight filters):** `duplicates`, `uninteresting_contigs`, `inconsistently_clipped`, `homopolymer`, `small_insert_size`, `long_gap`, `same_gene`, `hairpin` were missing (the library had no read-level model). New fragment/read-record API (`ArribaFragment`, `ArribaAlignment`, `ArribaCigarElement`, `ArribaExon`, `ArribaExonIndex`; `ArribaGene.Id`, event read lists; `ArribaFusionEvent.DiscordantMates` is now settable) and one method per filter. Details that the oracle pins: duplicates use `start - preclipping` / `end + postclipping` in `int` arithmetic with the lower coordinate first; `hairpin` ignores its `max_mate_gap` argument and `same_gene` its exon index (both unused in the C++); `long_gap` sums matching segments across indels and stops at any other operation; `homopolymer` inspects the READ bases on both sides of the clip (not the reference) joined by a space, and its splice exemption uses `is_breakpoint_spliced`.
- **F48 (A1-34, mismatches):** `FilterArribaMismatches`: `count_mismatches` (clips count as mismatches except the one at the breakpoint side, N bases are not counted, NUL at `size()`), the binomial coefficient in `unsigned` arithmetic (k > n wraps exactly as in C++), the single-precision p-value comparison, the +2 multimapper penalty unless the partner is viral, the random-hit estimate with the genome size of the interesting contigs. `1 - (1 - g/P)^C` is evaluated through `expm1`/`log1p` (Kahan identities) in double instead of `long double`. **Corrected by F139:** the conclusion drawn here, that this never changes a decision, holds only for the 3 421 evaluations of that probe (`gen9.py`: reads of at most 110 bases, most of the alignments that reach the branch short and with one mismatch). With more than 32 matching bases and many mismatches the rounding of `1 - g/P` in the original decides.
- **F49 (A1-34, multimappers + exon index):** `FilterArribaMultimappers` (alignment score incl. splice-site penalties, `fusion_has_more_support` total order, cluster handling by `strip_hi_tag`, counter decrement and event discard) and `ArribaExonIndex` (the interval index of `make_annotation_index`, looked up in three buckets like `is_breakpoint_spliced`). A first oracle layout error of mine (supplementary CIGAR clips mirrored the wrong way, which made every second supplementary alignment a 'mismatches' discard) was found by the probe statistics before the oracle was locked and fixed in `gen9.py`; no C# discrepancy was found by the oracle.
- Oracle: real C++ compiled with g++ -O1 (htslib `sam.h` stubbed), 70 random cases (3 900+ fragments), each filter on fresh state, the nine read filters chained as in `main()`, splice-site grid (> 5 000 positions), multimappers with 4-10 events per case (29 events lose all reads); C# identical on every value. Tests: `OncologyAnalyzer_ArribaReadFilters_Tests` (15). Targeted run 1678/0.
- Still open (A1-35/A1-36): recover/coverage stages (ITD, known fusions, in_vitro, spliced, no_coverage, genomic support, blacklist, mismappers) and the viral-contig filters (per-viral-contig read counts and coverage are not carried by the record API).
- Generator/harness provenance: `TestData/Oncology/{gen9.py,harness9.cpp,combine9.py}` (compile with the same `sam.h` stub; objects: annotation, assembly, read_compressed_file and the ten filter sources).


### Audit round 1, WP10 (A1-35, A1-36) — F50-F54

Sources opened (the WP8 clone of `suhrig/arriba` v2.5.1 `02bfd7d` and the release tarball; neutral User-Agent): `source/read_stats.{cpp,hpp}` (`coverage_t`), `filter_no_coverage.cpp`, `recover_internal_tandem_duplication.cpp`, `recover_known_fusions.cpp`,
`filter_blacklisted_ranges.{cpp,hpp}`, `filter_in_vitro.cpp`, `recover_both_spliced.cpp`, `filter_viral_contigs.cpp`, `filter_top_expressed_viral_contigs.cpp`, `filter_low_coverage_viral_contigs.cpp`, `annotation.t.hpp` / `annotation.hpp` (`get_annotation_by_coordinate`,
`combine_annotations`), `common.hpp` (`fusion_t`, `str_to_int`, `removeChr`), `documentation/04-Input-files.md` (blacklist format), `database/known_fusions_hg38_GRCh38_v2.5.1.tsv.gz` (format lines, MIT).

- **F50 (A1-35, coverage_t):** `IArribaCoverage` + `ArribaCoverage` = port of `coverage_t` (`resize`, `add_fragment` from BAM-like records, `fragment_starts_here`, `fragment_ends_here`, `get_coverage`). Reproduced quirk found while porting: `bam_cigar_type(op) == BAM_CSOFT_CLIP`
  compares a 2-bit mask (soft clip = 1) with 4, never true, so soft-clipped reads of a proper pair are not chimeric (executed). Oracle: 30 random cases (reads with all CIGAR operations, single-end, discordant, mates swapped) compare every non-zero window and 80 queries per case.
- **F51 (exon lookup):** `ArribaExonIndex.GetExons` (= `get_annotation_by_coordinate`): `combine_annotations` has `make_union = true` as default argument in `annotation.hpp`, so a range query returns the **union** of the exons at its two ends when their intersection is empty. The first port used the intersection and
  failed the oracle on an ITD whose breakpoints are in an exon and the following intron (C++ recovers it, the port did not).
- **F52 (A1-35, no_coverage, ITD, known_fusions, blacklist):** `FilterArribaNoCoverage`, `RecoverArribaInternalTandemDuplication` (float duplication rate, unsigned `breakpoint2 - breakpoint1`, fragment filters restored and counted, order dependence for shared fragments), `RecoverArribaKnownFusions`,
  `FilterArribaBlacklistedRanges`, `ParseArribaBlacklistItem` / `MatchesArribaBlacklistItem` (strand prefix, `chr`, `M` -> `MT`, asterisk prefix, strtol acceptance, keywords, 100-kb bins, `A && B || C || D && E && F` precedence of the known-fusion rescue). Data are text lines supplied by the caller (not embedded:
  blacklists 47-159 MB). Oracle: 70 event cases (each stage on fresh state in the iteration order of Arriba's `fusions_t`, printed by the oracle) with ITDs, known fusions of all item types, blacklist lines with garbage, comments, keywords, gene names, asterisk contigs; state changes: no_coverage 7, ITD 30 events + 113 fragments restored, known_fusions 20, blacklist 240.
- **F53 (A1-35, in_vitro, spliced):** `FilterArribaInVitro` (callback `ArribaGenesAt` for the gene index; double arithmetic `2 + 0.0001 * ...`, unsigned comparisons), `RecoverArribaBothSpliced` (two-pass dynamic `min_supporting_reads`, reciprocal events, `get_coverage` -1 wrapped to unsigned as in C++).
  Oracle: 30 cases (60-160 fragments, 25-55 events among 2-5 gene pairs): in_vitro 72 events discarded, spliced 81 recovered.
- **F54 (A1-36, viral contigs):** the 'BLOCKED' premise was wrong. `filter_viral_contigs` needs only the contig mask; `filter_top_expressed_viral_contigs` needs `mapped_viral_reads_by_contig` (one number per contig), the contig sequences (length and 12-mer sharing of related strains) and the genes of the host mate; `filter_low_coverage_viral_contigs`
  needs the coverage windows of `coverage_t`. All are plain caller inputs; the 93 MB RefSeq viral FASTA is only one possible source of the sequences and is not needed by the filters themselves. Ported: `FilterArribaViralContigs`, `FilterArribaTopExpressedViralContigs` (float expression, total-order sort, related-strain merge, intergenic-integration exemption), `FilterArribaLowCoverageViralContigs` (float arithmetic of the window statistics).
  Oracle: 15 cases, 836 fragments, three stages.
- Deviations: C++ undefined behaviour is not reproduced (dereferencing `end()` for an asterisk contig beyond the last contig, window indices beyond the track); iteration-order dependence documented in 5.5.
- Provenance: `TestData/Oncology/{gen10.py,harness10.cpp,combine10.py}`, object files of annotation, assembly, read_stats, read_compressed_file, filter_mismappers (k-mer helper) and the stage sources; `sam.h` stub with `bam1_t` (`core.tid/pos/flag/n_cigar`, `bam_get_cigar`) and the htslib `bam_cigar_type` macro.
- Left for WP12 (done, below): `genomic_support` / `no_genomic_support` / `assign_confidence` (A1-35) and `mismappers` (A1-35).


### Audit round 1, WP12 (A1-35 rest, A1-11) — F58-F60

Sources opened (the WP8 clone of `suhrig/arriba` v2.5.1 `02bfd7d`): `source/filter_genomic_support.{cpp,hpp}`, `filter_mismappers.{cpp,hpp}`, `read_compressed_file.cpp` (`autodecompress_file_t`, `tsv_stream_t`), `common.hpp` (`fusion_t`, `str_to_int`, `removeChr`), `annotation.cpp` (`is_breakpoint_spliced`), `assembly.{cpp,hpp}`,
`options.cpp` (`-D` 100000, `-m` 0.8, `-l` 100 and their ranges), `arriba.cpp` (order and parameters in `main()`: k 8, padding `max_mate_gap + 2*read_length_mean`), `documentation/04-Input-files.md` (file formats), `documentation/11-Internal-algorithm.md`.

- **F58 (genomic support):** `ParseArribaGenomicBreakpoints`, `MarkArribaGenomicSupport`, `FilterArribaNoGenomicSupport`, `RecoverArribaGenomicSupport`. Two behaviours of the C++ that look unintended are reproduced: for a downstream breakpoint 1 only the nearest genomic position is examined (the loop decrements the iterator for both directions), and the tolerance of an upstream breakpoint 1 is 4 instead of 5 bases.
  Executed proof (`hand12.py`): fusion 3000/3000 downstream/downstream with variants 3100/899999 and 3200/3100 stays unmarked; the mirror image upstream/downstream with 2900/899999 and 2800/3100 is marked with 2800/3100; variant 3004 supports an upstream breakpoint 3000, 3005 does not; for breakpoint 2 downstream 2995 does, 2994 does not. VCF records with FILTER `.` are dropped silently.
- **F59 (confidence):** `AssignArribaConfidence`, `ArribaConfidence`, `ArribaFusionEvent.Confidence`, `DiscordantMateListCount`. The e-value (float) is compared with double literals (0.3f > 0.3 is true), the coverage fraction is a float (10/1000 < 0.01 is true: medium, 10/999: high). `breakpoint_overlaps_both_genes` ignores the contigs: a translocation between genes with overlapping coordinates is scored as intragenic (executed: low instead of high).
- **F60 (mismappers):** `ArribaKmerIndex`, `FilterArribaMismappers`. Rounding down makes the documented "80% or more" 1 of 2, 2 of 3, 3 of 4 reads; a clipped segment of one base always counts as mis-mapped.
- Oracle: 218 locked cases (165 random + 53 boundary): 3 356 events for the genomic stages, 595 events and 3 451 fragments for mismappers, 4 551 parsed or rejected lines. Every line of both source files is executed by the locked corpus (gcov). Three further corpora of 1 500 cases each (seeds 11, 12, 13; not stored) were compared once. The C# port agreed on every value of all of them at the first run; no discrepancy had to be fixed.
- Not covered: the C++ undefined behaviour for a reverse split read that ends on the last base of its contig (read beyond an empty string) is not generated; the `.gz` branch of `autodecompress_file_t` is not executed (`bgzf.h` stubbed), the caller passes lines.
- Provenance: `TestData/Oncology/{gen12.py,hand12.py,harness12.cpp,instr12.py,combine12.py}`; objects annotation, assembly, read_stats, read_compressed_file, `filter_mismappers.cpp`, instrumented `filter_genomic_support.cpp`; g++ 13.3 `-std=c++11 -O1`, the `sam.h` stub of WP10.


### Audit round 2, WP15 (A2-2, A2-3, A2-5, A2-11, A2-12, A2-14) — F73-F78

Sources opened (suhrig/arriba v2.5.1 `02bfd7d`): `source/arriba.cpp` (order and arguments in `main()`), `merge_adjacent_fusions.cpp`, `filter_both_intronic.cpp`, `recover_internal_tandem_duplication.cpp`, `annotation.cpp` (`exonic`), `assembly.cpp` (`load_assembly`), `read_chimeric_alignments.cpp` (read bases), `read_stats.cpp`,
`filter_mismatches.cpp`, `filter_multimappers.cpp`, `filter_mismappers.cpp`, `filter_homopolymer.cpp`, `filter_top_expressed_viral_contigs.cpp`, `filter_low_coverage_viral_contigs.cpp`, `Makefile` (htslib 1.22.1); samtools/htslib `hts.c` (`seq_nt16_table`, 1.21 to 1.24) and `sam.c` (`parse_cigar`).

- **F73 (A2-2, merge_adjacent):** `split_read1_list` and `split_read2_list` of merged internal tandem duplications are inserted into the lists of the remaining event; `MergeAdjacentFusions` only added the counts, so `internal_tandem_duplication` did not see the reads of the merged events. `discordant_mate_list` is not merged.
- **F74 (A2-3, intronic):** `list_contains_exonic_reads` reads the fragments that are not discarded at that moment. The port read a flag set before the chain started. `ArribaAlignment.IsExonic` (= `alignment_t::exonic`) added; the flags remain for events without lists.
- **F75 (A2-5, letters):** `load_assembly` applies `toupper` to every FastA line. The ports compared soft-masked references as they were: `mismatches`, `multimappers`, `homologs`, `mismappers`, the k-mer indices and the related-strain test of `top_expressed_viral_contigs` were wrong for lower-case bases. Read bases come from the four-bit code of the BAM record (`seq_nt16_str[bam_seqi(...)]`),
  so they are always upper case. Executed with pysam 0.24.1: `ACGTNacgtnUuRrYyKkMmSsWwBbDdHhVv=.XxZz*-` is stored as `ACGTNACGTNTTRRYYKKMMSSWWBBDDHHVV=NNNNNNN`. (`U` is read as `T` since htslib 1.22; 1.21 stored `N`. Arriba v2.5.1 is linked with 1.22.1.)
- **F76 (A2-11, CIGAR):** `ParseCigar` accepted `10`, `M`, `10M5` and lengths that overflow. Executed with pysam 0.24.1 / htslib: these are refused; `0M10M`, `010M` and 268435455 are accepted, 268435456 is not.
- **F77 (A2-12, arguments):** see section 5.5 of the algorithm document. Codons, executed with Biopython 1.89: `-AA`, `--A`, `...`, `*AA`, `XXX`, `TAX` raise `TranslationError`; `---` gives `-`, `GCX` gives `A`, `NNN` gives `X`.
- **F78 (A2-14, chained oracle):** `harness15.cpp` builds a random genome (written as soft-masked FastA and read by `load_assembly`), annotation, coverage, structural variants, blacklist, known fusions and chimeric fragments, and runs the unmodified stages: 14 read-level stages, `find_fusions`, 28 event stages. The annotation of the alignments is the block of `arriba.cpp` itself (extracted by `run15.sh`).

| 700 cases, 56 269 events (18 494 ITDs), 165 864 fragments, 8 627 489 compared values | Before | Lists merged only (F73) | After |
|---|---|---|---|
| Reference in upper case: values that differ / events with another final filter | 244 971 / 789 (780 ITDs) | 15 053 / 525 (519 ITDs) | 0 / 0 |
| Soft-masked reference as in the FastA file | 1 360 631 / 3 812 (1 154 ITDs) | not run | 0 / 0 |
| Reference in lower case | 1 836 010 / 5 239 (1 488 ITDs) | not run | 0 / 0 |
| Reference soft-masked, reads in mixed case | 2 401 228 / 5 265 (1 514 ITDs) | not run | 0 / 0 |

- Not covered: `inconsistently_clipped`, `long_gap`, `low_coverage_viral_contigs`, `marginal_read_through` and `many_spliced` ran in every case but changed nothing in this corpus (their own oracles of WP8-WP10 lock them). `find_fusions`, the annotation of the alignments and the counts of `coverage_t` are not ported as chain steps: their results are part of the initial state.
- Provenance: `TestData/Oncology/{run15.sh,harness15.cpp,select15.py}`, `arriba_chain_oracle.txt.gz` (14 cases); g++ `-std=c++11`; `sam.h` (macros) and `bgzf.h` stubbed (`stub/`). WP16 regenerated the file with a fixed address space layout, see F85.


## Audit round 2, WP16 (F79-F86)

Sources opened: `FusionFilter/lib/Gene_overlap_check.pm`, `util/promiscuity_filter.pl`, `util/blast_filter.pl` (commit acc3b31), `STAR-Fusion` driver and `util/*.pl` (commit b200123), Arriba v2.5.1 `arriba.cpp`, `filter_homologs.cpp`, `filter_mismappers.cpp`, `output_fusions.cpp`, `annotation.cpp`. For the nomenclature (F79) see `ONCO-FUSION-002-Evidence.md`.

- **F80 (A2-9, gene without a stored span):** `Gene_overlap_check.pm` L35: `my $struct = $GENE_TO_SPAN_INFO{$gene_id} or confess "Error, no gene span info stored for gene $gene_id"` (the same in `are_genes_overlapping`, L44-45): the original stops. `DetectFusions` throws an `ArgumentException` that names the gene, only when a decision needs the span: a paralog of an alternate partner, or more partners than `MaxPromiscuity`. Before, a missing span counted as "no overlap" (a fusion was dropped) or was left out of the locus count (a promiscuous gene passed).
- **F81 (A2-10):** read counts are summed in 64 bits. A candidate whose sum exceeds `int` raises an `ArgumentException`; `ComputeTotalSupport` raises an `OverflowException`. Before, (2 147 483 647, 1, 5) gave a negative sum and the call disappeared.
- **F82 (A2-13):** `default(FusionFilterOptions)` has every filter switched off, which no caller can want by accident; `DetectFusions` treats it as "not given". Expected set of the test from the Perl support filter. `default(FusionDetectionThresholds)` is 0 / 0 / 0, a meaningful setting ("no minimum support"), and stays so.
- **F83 (A2-20, one k-mer index):** `arriba.cpp` calls `make_kmer_index` once and passes the result to `filter_homologs` and `filter_mismappers`. The library had two indexes with the same rule. Both now use one routine, and `FilterArribaHomologs` / `IsArribaHomolog` have overloads that take the `ArribaKmerIndex` of the run: equal to the executed original on 1 952 gene pairs, on 43 event sets and in the chain of all stages.
- **F84 (A2-20, table):** `FusionCall.Candidate` carries the row of `fusion_candidates.preliminary` (after merging), with `LeftGene`, `RightGene` and the break entropies. Oracle: `gen_starfusion_table.py` runs the unmodified scripts in the order of the driver on 12 random tables (396 candidates); the 107 rows written from the calls alone are equal in every column and in the order. `append_breakpoint_junction_info.pl` and `FusionAnnotator` need a genome and an annotation database and were **not** executed: their columns are part of the random input.
- **F85 (A2-15, generators):** every generator runs from `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Oncology/` (`README.md` there: commands, versions, seeds). Regenerated and compared: all stored oracles equal, except the chained one. Its harness depended on the address space layout, because Arriba orders genes and exons by their addresses in some places (the gene sets of an alignment and `exonic_length`; 12 runs of the same four cases gave 12 different outputs). `run15.sh` now fixes the layout with `setarch -R`; two complete runs are identical, the same 14 cases are selected, and the new file replaces the stored one. The C# stages equal it without a change.
- **F86 (A2-16 to A2-18):** statements of the algorithm document, the TestSpecs, the report and the XML comments corrected against the code.

## Audit round 2, WP17 (F87-F90)

Sources opened (clone of `suhrig/arriba` v2.5.1 `02bfd7d`): `source/arriba.cpp`, `annotation.{cpp,hpp,t.hpp}`, `common.hpp`, `fusions.cpp`, `read_stats.cpp`, `read_chimeric_alignments.cpp`, `filter_proximal_read_through.cpp`, `filter_low_entropy.cpp`, `filter_marginal_read_through.cpp`, `filter_end_to_end.cpp`,
`options.cpp`; `bits/hashtable.h` and `bits/hashtable_policy.h` of g++ 13.3.

- **F87 (A2-1, from alignments to events):** the library started at the events; every caller had to write `find_fusions` and the annotation of the alignments. Ported: `mark_multimappers`, `detect_strandedness`, `assign_strands_from_strandedness`, `annotate_alignments` with the dummy genes of `main()`, `estimate_fragment_length`, `find_fusions`,
  `predict_fusion_strands`, `predict_transcript_start`. The events come in the order of `std::unordered_map` of libstdc++ (hash of `common.hpp`, bucket numbers of `_Prime_rehash_policy`, insertion and rehashing as in `_M_insert_bucket_begin` and `_M_rehash_aux`), because `homologs`, `select_best`, `relative_support`, `isoforms` and `mismappers` depend on it.
- **F88 (A2-7, one annotation, no callbacks):** `BuildArribaGeneAnnotation` makes genes, exons and both indices from the `FusionGeneAnnotation` of `ResolveFusionTranscripts`. `ArribaExonIndex` answers `get_spliced_distance` and `calculate_intronic_fraction`; `FilterArribaIntragenicBothExonic`, `EstimateExpectedFusions` and `FilterArribaEndToEnd` have overloads that take it.
- **F89 (A2-1, list-level filters):** `FilterArribaReadThrough`, `FilterArribaLowEntropy`, `FilterArribaMarginalReadThrough`. `low_entropy` overwrites the filter of discarded split reads that look like a tandem duplication, except `duplicates`. The comment of `IsProximalReadThroughFragment` asked for the bounds of the biggest gene;
  `get_boundaries_of_biggest_gene` returns the lowest start and the highest end of all genes.
- **F90 (gene bounds):** when a file uses one transcript identifier in several genes, `BuildFusionGeneAnnotation` gave each of these genes the bounds of all exons of the transcript, and a gene counted as coding when the CDS lay on an exon of the other gene. `read_annotation_gtf` uses the exons that name the gene. Found by the oracle (20 of the first 100 cases, contig 9).

Numbers: 9 000 random cases (0-8999), 34 074 134 compared values, no difference: 4 785 628 of alignments, 14 583 429 of exons, 4 463 172 of genes, 7 116 039 of events, 1 108 865 of read lists, 1 125 000 of spliced distances (225 000 queries), 446 321 intronic fractions, 1 008 cases with a fragment length, 328 / 266 cases detected as stranded / reversely stranded.
Iteration order: equal to the C++ program for 1, 13, 14, 29, 30, 1 000 and 100 000 elements with random and with small keys.

- Limits of the oracle: it uses alignments that lie on their contig (beyond it Arriba reads outside of the coverage) and at most one record per exon, transcript identifier and gene (`std::sort` leaves the order of equal exons open). Arriba shrinks only one of several genes when it drops one of its six erroneous GENCODE transcripts; in GENCODE each belongs to one gene.
- `read_chimeric_alignments` follows in WP18.
- Provenance: `TestData/Oncology/{run17.sh,harness17.cpp,select17.py}`; `run_arriba_oracles.sh <arriba> <work> find_fusions` writes the stored file again (identical).

## Audit round 2, WP18 (F91-F92)

Sources opened (clone of `suhrig/arriba` v2.5.1 `02bfd7d`): `source/arriba.cpp`, `options.{cpp,hpp}`, `read_chimeric_alignments.cpp`, `common.{cpp,hpp}`, `assembly.cpp`, `annotation.{cpp,t.hpp}`, `read_stats.cpp`, `filter_long_gap.cpp`, `filter_intragenic_both_exonic.cpp`, `Makefile`; htslib 1.22.1 `sam.c` (`sam_parse1`, `bam_endpos`), `htslib/sam.h`.

- **F91 (A2-1, from SAM records to chimeric alignments):** `ReadArribaChimericAlignments` ports `read_chimeric_alignments` with `extract_read_through_alignment`, `is_tandem_duplication`, `clipped_sequence_is_adapter`, `is_clipped_at_correct_end`, `is_pristine_alignment`, `add_chimeric_alignment`, `disjoin_split_read_segments`, `remove_malformed_alignments` and `is_interesting_contig`.
  It takes the records of `SequenceIO.ReadSam`; the reader has every field that is needed, nothing was added to it. BAM and CRAM have to be converted to SAM text.
- **F92 (A2-1, the whole run):** `RunArriba` runs every stage in the order of `main()` with the options and defaults of `options.cpp`. Before, a caller had to know the order, the values that are passed from stage to stage and the counts of all reads.
- Behaviour of the original that looks unintended (table in section 5.5 of the algorithm document) was executed, not only read: single-end fragments of a separate `Chimeric.out.sam` are all discarded by the second check (the oracle contains such cases); `make_annotation_index` crashed (SIGSEGV) on an input with fewer genes than contigs, so the generator makes more genes than contigs.

Numbers: 6 001 cases (0-5999 and the worked example 1000000), 33 204 303 compared values, no difference. In the first 3 001 of them Arriba ends with one of its errors 97 times (29 missing contig sequences, 27 without normal reads, 41 without chimeric reads); the other 2 904 contain 172 196 events, 5 749 of them not discarded; 183 cases have a
measured fragment length, 131 / 139 are detected as stranded / reversely stranded. Every filter that discards events is the final filter of some event; the rarest are `long_gap` (5) and `marginal_read_through` (3). Contig patterns: 22 named cases and 100 000 random ones (26 616 matches), equal to the original function.
Speed: 2 000 000 records (260 MB of SAM text) are read and turned into fragments in 12.7 s, 5.4 s of it by `SequenceIO.ReadSam`; the stages take 0.6 s for 14 931 events.

- Limits of the oracle: reads lie on their contigs; there are more genes than contigs (see above); pairs that are flagged as proper and have their mates on two contigs follow in WP19. Input that Arriba reads with undefined behaviour is not compared (table in section 5.5 of the algorithm document).
- Not executed: Arriba on BAM or CRAM files and on real sequencing data. The rows of `fusions.tsv` with tags and protein domains follow in WP19.
- Provenance: `TestData/Oncology/{run18.sh,harness18.cpp,select18.py}`, htslib 1.22.1, hat-trie 0.6.0 (the versions of Arriba's `Makefile`). The addresses of genes ascend as in `find_fusions` (WP17). `run_arriba_oracles.sh <arriba> <work> pipeline` writes the stored file again (identical).

## Audit round 2, WP19 (F93-F96)

Sources opened (clone of `suhrig/arriba` v2.5.1 `02bfd7d`): `source/output_fusions.cpp`, `annotate_tags.cpp`, `annotate_protein_domains.cpp`, `arriba.cpp`, `read_chimeric_alignments.cpp`, `common.hpp`, `assembly.{cpp,hpp}`, `filter_blacklisted_ranges.cpp`.

- **F93 (A2-8, the output files):** the library returned events; the columns that Arriba makes only when it writes (`fusion_transcript`, `peptide_sequence`, `reading_frame`, isoforms, `type`, names of intergenic breakpoints, tags, domains, filters with their numbers of reads) and the order of the lines were missing. Ported: `pileup_chimeric_alignments`,
  `get_sequence_from_pileup`, `get_fusion_transcript_sequence`, `sort_fusions_by_support`, `sort_fusions_by_rank_of_best`, `gene_to_name`, `get_fusion_type`, `get_fusion_strand`, `get_transcripts`, `fill_gaps_in_fusion_transcript_sequence`, `write_fusions_to_file`, `load_tags`, `annotate_tags`, `get_reading_frame`, `translate_reference_protein`.
- **F94 (site of genes that share a transcript identifier):** `ResolveFusionTranscripts` counted the exons of all genes that use the identifier. Executed: gene D has the exons 561-580 and 741-760 of transcript TC, gene C the exon 601-700 with a CDS and the same identifier; breakpoint 680 in D is `intron`, 750 is `exon`; the C# code said `CDS` and `3'UTR`. `get_fusion_site` tests `(**exon).gene == gene` and
  `gene->is_protein_coding`.
- **F95 (unknown bases in the peptide):** `ResolveFusionTranscripts` left out bases that the reference has as `N`, so the reading frame was shifted behind them. Arriba replaces them by `?` at the end of `get_fusion_transcript_sequence`, and `get_fusion_peptide_sequence` translates codons with a `?` (`?`, or the residue when the base does not matter). Executed (`harness13.cpp`): `MQYG??PYCM|KS?NTQSCGFGDLKPIDCV` (the last residue since F196),
  in-frame; before: `MQYGlsllh|eifNTQSCGFGDLKPIDC`. For breakpoint 680 of gene C (`MQYG??PYCM|ialn*`, out-of-frame) the shift even made the fusion in-frame (`MQYGlsllh|dCP*`).
- **F96 (A2-45, proper pairs on two contigs, one of them viral):** no defect. The cases from 2000000 on contain such pairs; `mapped_viral_reads_by_contig` is equal in all of them. Without the count for the other mate the numbers differ in most of the stored cases (one of the changes in the TestSpec).
- Difference between the output table and an existing function, not changed: `ClassifyFusionPeptide` returns `Unknown` for a peptide without junction, where `is_in_frame` reads behind the end of the string; the table reproduces the result.
  A second one, the direction of transcription in `GetRetainedProteinDomains`, is F100 (WP25 below).

Numbers: 1 800 generated inputs (cases 0-599, 2000000-2000399, 2001000-2001399, 2002000-2002399), 8 113 801 compared values, of these 97 992 lines and line counts of `fusions.tsv` and `fusions.discarded.tsv`: no difference. 18 inputs end with `std::out_of_range` in the original and `ArgumentException` here: a read of an event is a primary alignment with hard-clipped bases,
whose CIGAR string is longer than its bases. `get_fusion_type`: 3 072 combinations of its inputs (`from18 types`), equal; the types `deletion/5'-5'` and `deletion/3'-3'` occur only there, because they need breakpoints 400 kb apart.

- Order of the isoforms: the unmodified program visits them in the order of their addresses. It wrote another isoform than the variant ordered by transcript id in 23 of the 600 cases from 0 on and in 45 of the 1 200 cases of the other ranges. All comparisons above are with the ordered variant; the stored cases are those in which both write the same.
- One comparison of iterators of two different lists in `get_fusion_transcript_sequence` (`read != split_read2_list.end()` while `read` is in `split_read1_list`) ends the loop at once when one list lies directly behind the other in memory. That cannot happen with `malloc`, whose blocks have a header, but did with the allocator of the harness; it now leaves a gap.
- Not executed: Arriba on real sequencing data. Open in the original itself: the order of events that are equal for the sort when there are more than 16 of them (`std::sort`); no difference came from it (F139-F145: one, in case 4001173 of 1 750 further ones, two events of a reciprocal translocation change places).
- Provenance: `TestData/Oncology/{run18.sh,harness18.cpp,select19.py}`; `run_arriba_oracles.sh <arriba> <work> output` writes the stored file again (run 2026-12-23: identical text; `pipeline` and `transcripts` also, after the changes of their harnesses).

## Audit round 2, WP20 (F97-F99)

Sources opened and executed: `STAR-Fusion/STAR-Fusion` at `b200123`: `STAR-Fusion` (order of the commands, `get_num_total_rnaseq_frags`), `util/STAR-Fusion.map_chimeric_reads_to_genes`, `util/STAR-Fusion.handle_multimapping_reads`, `util/STAR-Fusion.predict`, `util/STAR-Fusion.filter`, `util/append_breakpoint_junction_info.pl`,
`PerlLib/ChimericCigarParser.pm`, `PerlLib/SeqUtil.pm`; `FusionFilter/FusionFilter` at `acc3b31`: `lib/Gene_overlap_check.pm`; `ctat-genome-lib-builder` at `c1efb86`: `util/gtf_to_exon_gene_records.pl`, `util/gtf_to_gene_spans.pl`; Set::IntervalTree 0.12 (`IntervalTree.xs`, `interval_tree.h`). Opened, not executed: STAR
`ChimericAlign_chimericJunctionOutput.cpp`, `ReadAlign_chimericDetectionOldOutput.cpp`, `ParametersChimeric_initialize.cpp` (columns of the two file formats; the header always has 21 names, the last column of the data lines only with `--outSAMattrRGline`).

- **F97 (A2-6, no path from STAR to `DetectFusions`):** the caller had to group the reads. Ported: the three scripts, `append_breakpoint_junction_info.pl` and the gene spans of the genome library. The unmodified scripts and the library read the same files and the results are compared as text, from the genes of every segment to the final table and its scores:
  3 999 random cases (numbers 1000-2999 and 10000-11999; one more stops in `append_breakpoint_junction_info.pl`), 525 669 lines with 6 202 449 values, among them 282 188 mapped alignments, 107 887 removed reads, 49 194 candidates and 5 855 final fusions (5 088 `ONLY_REF_SPLICE`, 674 `INCL_NON_REF_SPLICE`, 93 `NO_JUNCTION_READS_IDENTIFIED`): no difference. The first 2 000 were made with an earlier version of the generator, without genes on both strands and without identifiers used as symbols.
- **F98 (score of candidates without junction reads):** `score_fusion` halves the score of every splice type except `ONLY_REF_SPLICE`. The library could not express `NO_JUNCTION_READS_IDENTIFIED` and gave the full score. Executed for J = 0, S = 7: 3.5; before: 7. The scores of the final fusions of all generated cases, 93 of them of this type, are equal.
- **F99 (identifier used as symbol):** a gene whose `gene_name` is the same as its `gene_id` (GTF files of RefSeq genes from UCSC) is `ID^ID` in STAR-Fusion; the gene model could not tell it from a gene without a symbol, which is `ID`. `FusionGene.HasSymbol` (internal) keeps the difference. It shows in `LeftGene` and `RightGene`: 131 of 1 202 candidate lines of 100 generated cases before, none after.
- Found by the large comparison in the first version of the port, before it was committed: (1) the binary search for the first exon used `Array.BinarySearch`, which returns any of several equal keys, and missed genes in 12 of 52 512 alignments; now `SortedSearch.LowerBound`, which replaces the private copy also in `ResolveFusionTranscripts` and `GetRetainedProteinDomains`
  (their keys are distinct, no change); (2) `chr1` and `1` were taken as one contig; (3) of exons of one gene on both strands at the same distance the first by coordinates was taken; now the order of the search tree is reproduced (`RankInTree`; order for 1 to 300, 5 000 and 100 000 intervals compared with the Perl module).
- Behaviour of the original that is kept although it looks unintended: the sign of `-20p` is not read; exons of one or two bases, blocks of one base and overlaps by the last base do not count; an exon is recognised by gene, coordinates and strand without the contig, so of a gene with the same coordinates on two contigs (pseudoautosomal regions with one identifier) only
  the first contig has it; `--brktp_fuzz_dist` takes no value and sets the tolerance to 1 (here `SpanningFuzz`).
- Contig start: `samtools faidx c:0-16` prints no base and ends with 0, so the script writes an empty dinucleotide and 0.0000; for `c:-1-15` it ends with 1 and the script stops. The library gives the values of the first in both cases.
- Not executed: BLAST and FusionAnnotator (similar genes, similar regions and annotations are random input), and real sequencing data. The older format with 14 or 15 columns passes the first script only after filling it up to 21 columns.
- Not compared: exons of one gene on both strands with the same coordinates whose lines have different sources (column 2 of the GTF file comes before the strand in `sort`, and the annotation object does not keep it), and sorting in another locale than C.
- Provenance: `TestData/Oncology/gen_starfusion_predict.py`, README there; stored: 40 cases from number 0, two runs with the same bytes (perl 5.38.2, samtools 1.19.2).

## Audit round 2, WP25 (F100-F102)

Sources opened (Arriba v2.5.1 `02bfd7d`): `source/annotate_protein_domains.cpp`, `output_fusions.cpp`, `fusions.cpp` (`predict_fusion_strands`, `predict_transcript_start`), `annotation.cpp`, `annotation.t.hpp` (`get_annotation_by_coordinate`), `read_chimeric_alignments.cpp`, `arriba.cpp`. Executed: the whole program (`harness18.cpp`).

- **F100 (A2-46, strand of a partner in `GetRetainedProteinDomains`):** `annotate_retained_protein_domains` reports nothing if `predicted_strands_ambiguous || predicted_strand != gene->strand`. The public function had only the role of the partner (5' or 3') and took the strand from the side of the breakpoint. From the source, both are the same in every branch of
  `predict_transcript_start` except two: strands that could not be predicted, and the guess for a read-through event without split reads, where a gene 1 on the reverse strand becomes the 5' gene (`TRANSCRIPT_START_GENE1` for `gene1->strand == REVERSE && direction1 == DOWNSTREAM`), although it loses its start. Executed, 119 328 lines of 2 100 generated inputs: 16 265 with unknown strands (for 8 188 the side of the breakpoint shows a gene in sense direction),
  9 895 with another strand than that of the side, all of them read-through events without split reads with gene 1 on the reverse strand, 5 583 of these with domains. New: overloads of `GetRetainedProteinDomains` and `AnnotateRetainedProteinDomains` with `FusionTranscribedStrand`, `ArribaFusionEvent.TranscribedStrand1/2`; the output table uses the same function. The overloads without strand are unchanged:
  for them the strand follows from the breakpoint, as in all other branches.
  Open (done as F128): `ResolveFusionTranscripts` also takes the strand from the side of the breakpoint, so for these read-through events it finds no isoform of gene 1. The output table does not use that part and is equal to the original (1 229 of the 9 895 lines name an isoform of the 5' gene, 102 have a peptide).
- **F101 (A2-47, only one 5' isoform is tried when the 3' part has none):** the code was right, the rule was not tested. It decides only if the first isoform does not give `in-frame` and a later one does. `is_in_frame` accepts a peptide without `|` in which any residue of the wild-type protein occurs, which needs a 3' part of one base behind an incomplete codon. In 1 000 generated inputs
  (2000000-2000999, 38 478 lines in the last 850) the original and a variant that tries all isoforms write the same. Case 3000000 is made by hand (`two_isoforms` in `harness18.cpp`): the original writes isoform `A1` and `.`; the variant `A2`, `in-frame`, `DQETLDLAYINLCLAPQVSDGR`, which is also what the original writes when the GTF file has `A2` only.
- **F102 (A2-47, `exonic` before the site):** the condition cannot decide; removed. `get_fusion_site` calls a breakpoint `intron` if the event is not exonic or if no exon of the gene has the breakpoint. A breakpoint is the first or last base of an alignment. `annotate_alignment` asks for the exons at both ends (`get_annotation_by_coordinate`: the common ones, or if there are none, all of them) and calls the
  alignment exonic if there is one. So if an exon has the breakpoint, the event is exonic, and if the event is not exonic, no exon has it. Executed: 766 generated inputs, 70 144 breakpoints: 49 148 exonic and in an exon, 18 520 neither, 2 476 exonic by the other end only, 0 not exonic but in an exon; the original without the condition writes the same lines for the 1 000 inputs above.
- The whole comparison of WP19 with the changed code: 3 300 inputs (800 numbers twice, made by two versions of the generator), 16 169 224 values, among them 191 374 lines and line counts of the two files: equal. One of the 38 inputs that end with `std::out_of_range` was reported first: the original stops while it writes `fusions.tsv`, the library throws there too,
  but `ArribaPipelineOracle.Replay` asked only for `fusions.discarded.tsv`. It now writes both files; all 38 are equal.
- `pfam` and `eml4_alk` run again after the last change of `harness13.cpp` (2026-12-25, Ensembl release 116): identical. `output`: the text of the old cases is identical, case 3000000 is new.

## Audit round 2, WP26 (F128-F131)

- **F128 (A2-50, strand of a partner in `ResolveFusionTranscripts`):** `get_transcripts` returns nothing if `predicted_strands_ambiguous || predicted_strand != gene->strand`; the function took the strand from the side of the breakpoint. New: an overload with a `FusionTranscribedStrand` for each partner. The strand decides which gene has isoforms. The base next to the junction, which
  `get_transcripts` compares with the splice sites, is the last one of the 5' part in the direction of the strand and the first one of the 3' part as seen from its breakpoint (`get_fusion_transcript_sequence` reads the 3' part by `direction == UPSTREAM`). Executed:
  (1) `harness13.cpp` with given strands (`STRANDS=1 gen13.py`, seeds 101-106, `get_transcripts` with maps ordered by identifier): 120 000 fusions, 47 903 with the strand of the side, 24 021 without strand, 48 076 with the other strand; sites, both isoforms, frame and domains are equal in all of them. Before, 22 798 of the first 40 000 differed. 600 fusions of seed 21 are stored.
  (2) The whole program (3 160 generated inputs of WP18/WP19, the same maps), lines of both files with at least one annotated gene whose strands do not follow from the breakpoints: 16 818 without strand (no isoforms and no frame in both programs) and 1 781 read-through events with a transcript, whose 5' gene is on the reverse strand. In 1 540 of these senses, sites, `transcript_id1` (1 487 lines have one) and `transcript_id2` are equal.
  The other 241 have non-template bases. The original puts them next to the breakpoint, which is the wrong end of this part, so that they come first in the transcript; `get_transcripts` takes them for the whole 5' part and finds no isoform. `ResolveFusionTranscripts` names the isoform that fits the reads (deviation).
  The frame is equal (`.`) in 1 378 of the 1 540. In the other 162 the original prints `out-of-frame` (130) or `stop-codon` (32). All 162 have split reads that filters discarded: `get_fusion_transcript_sequence` tests the lists of the reads and leaves out the `...` at the junction, `predict_transcript_start` tests the counts of the reads that passed. The peptide then ends at the far end of the reads, which is no junction,
  so `ResolveFusionTranscripts` says NotPredicted (deviation). `GetArribaOutputRows` prints what the original prints in all these lines.
  (3) For lines with the strand of the side and two genes (57 101), the positions of the assembled transcript give the isoforms of the file in 56 276. In the others several isoforms fit equally well and the frame decides, which the original takes from the assembled reads (with gaps and mismatches) and this function from the whole isoforms.
- **F129 (`transcript_id2` without an isoform of the 5' gene):** `write_fusions_to_file` prints the last 3' isoform it tried also when `transcript_id1` is `.` (5 903 of the 172 414 lines of these inputs). `FusionTranscriptResolution` had no place for it, because `Selected` is null then. New: `ThreePrimeTranscript`.
- **F130 (A2-44, CIGAR):** `ArribaAlignment.ParseCigar` had its own parser; it now maps the result of `Core.Cigar.Parse`. Both accept and refuse the same strings (F76); only `*` is an empty list there and refused here.
- **F131 (functions that exist elsewhere):** `log1p`/`expm1` (`StatisticsHelper`), `toupper` (`SequenceCase.ToUpperAscii`), the complement of A, C, G, T (`SequenceExtensions`), `lower_bound` in a `SortedList` (new overload of `SortedSearch.LowerBound`), the loop over the isoforms and `translate_reference_protein` (one implementation for the output table and for `ResolveFusionTranscripts`).

## Audit round 3, WP28 (F139-F145)

Executed: the whole program (`harness18.cpp`, new range from 4000000 on: reads of 77 to 300 bases with up to 15 % errors, unknown bases, transcript identifiers in two genes, contigs above 3 Mb, the named GENCODE transcripts, `ref_gene_name`), once as it is and once with the isoforms in the order of their
identifiers. Lines of the output files are compared where both agree. 1 750 cases (6 668 309 values) and 300 cases of the older ranges (1 341 419 values, no difference). The library of before differs in 459 of the last 950 cases (31 909 values).
Now 18 values in 8 cases differ: 7 cases with an isoform that has repeated or overlapping exons (deviation 14, reproduced since WP30: F152), one with the open order of two equal events (see WP19).

- **F139 (A3-1, last term of `filter_mismatches`):** the original computes `1 - pow(1 - g/P, C)` with `P = 4^(L-m)` as an 80-bit `long double`. `1 - g/P` has 64 significant bits, so that for `P > 2^64` the quotient counts in steps of 2^-64 only, and at `g/P <= 2^-65` not at all: the result is 0 and the read is kept, also when
  `C` is infinite. Double precision with `expm1`/`log1p` gave the exact power and discarded these reads (and kept a few that the rounding of the original makes likelier). `FilterArribaMismatches` now rounds the quotient in the same way. Executed with `test_mismatch_probability`: the smallest genome that discards a read, for every length up to 320 and every
  number of mismatches (51 680 pairs). Pairs with another result, before and now: 11 143 and 2 with the default cut-off, 22 583 and 3 with `-V 0`; the remaining ones differ by one base at genomes above 7.7e12 bases. For a human genome and the default cut-off the reads concerned have 129 mismatches or more.
- **F140 (A3-2, transcripts above 3 Mb):** `read_annotation_gtf` removes "non-unique or unreasonably large" transcripts, not only genes. `remove_transcript` deletes the exons of the transcript but adapts one gene only, that of the last exon record: it shrinks to its other transcripts or is removed. Other genes of the transcript keep their bounds, even without exons; reads in them
  are annotated with the gene, and the site is `intron`. The size of a gene is tested before that, from its second exon record on. All of this is reproduced; `FusionGene.Transcripts` can be empty. `get_fusion_site` compares with the bounds of the gene: `ResolveFusionTranscripts` took those of all exons of its isoforms.
  Open: transcripts above 3 Mb are taken in the order of the file, by Arriba in that of a hash table (deviation 13). Ensembl 116 (human, 646 577 transcripts) has none above 3 Mb.
- **F141 (contigs of the annotation):** Arriba numbers the contigs that are not among the interesting ones of the assembly by their first line in the GTF file that names a gene, of whatever feature; the library took the genes that remain. The order decides which breakpoint is the first and how equal events are sorted.
- **F142 (A3-4, attributes):** `get_gtf_attribute` searches the text for `gene_name "`, so `ref_gene_name "ALK"` (StringTie) is a symbol. The same holds for `gene_id` and `transcript_id` and for the regular expressions of STAR-Fusion's `gtf_to_exon_gene_records.pl` and `gtf_to_gene_spans.pl`; all three were executed. An empty `gene_name ""` is no symbol for STAR-Fusion, which then uses the identifier.
  STAR-Fusion takes `X` from `gene_name ""; ref_gene_name "X"` (reproduced since WP30: F156). GFF3 tags are compared as a whole.
- **F143 (A3-3, `HasPrematureStop`):** ONCO-FUSION-003.
- **F144 (A3-5, arguments):** null lines, null alignment fields, null symbols and null read names give `ArgumentException`; thresholds that are negative, NaN or infinite, undefined sites and blacklist types and `whichBreakpoint` other than 1 and 2 `ArgumentOutOfRangeException`. The option parser of STAR-Fusion (Getopt::Long, executed) refuses `nan` and `inf`. It accepts negative numbers, which act like 0; the library refuses them,
  except for `AggregateNovelJunctionDist`, where a negative number has a meaning. Percentages above 100 stay possible. `MatchesArribaBlacklistItem` is compared directly with `matches_blacklist_item` for every type at both breakpoints.
- **F145 (A3-11, A3-12):** letters of Arriba's options in comments (`-V`, `-M`, `-Z`, `-Q`) and statements that later packages had overtaken (bundled lists, extraction of reads, deviation 11).

## Audit round 3, WP29 (F146-F151)

Opened and executed, unmodified: FusionAnnotator 99f0118 (the submodule commit of STAR-Fusion b200123): `FusionAnnotator`, `util/fusion_to_coding_region_effect.pl`, `util/FusionCodingEffect.pm`; ctat-genome-lib-builder c1efb86: `gtf_to_gene_spans.pl`, `build_fusion_annot_db_index.pl`, `index_blast_pairs.pl`, `build_prot_info_db.pl`, `index_pfam_domain_info.pl` with
`Gene_obj.pm` and `Longest_orf.pm`; STAR-Fusion b200123: `column_exclusions.pl`, `incorporate_FFPM_into_final_report.pl`, `append_breakpoint_junction_info.pl`, `DelimParser.pm`. Generators: `gen_starfusion_output.py`, `gen_starfusion_predict.py` with FusionAnnotator as last argument.

| Comparison | Stored cases | Large run (other case numbers) |
|---|---|---|
| Annotations | 100 cases, 2 479 names: no difference | 2 000 cases, 49 124 names: 3 cases differ, each with one identifier on the contigs `chr9` and `9` (deviation 11) |
| Best coding effect | 100 cases, 656 fusions: no difference | 2 000 cases, 13 107 fusions (2 863 in frame, 5 190 frame shifts, 5 054 without effect): no difference |
| All coding effects (`--show_all`) | 1 360 | 25 171: no difference |
| *EML4* and *ALK*, Ensembl 116 and GRCh38 | 8 exon fusions, 48 effects: no difference | 368 fusions (exon ends, positions in and next to the CDS, both directions), 35 isoforms, 16 881 effects: no difference |
| Table, abridged table, header with coding effect | 100 cases | 2 000 cases: no difference |
| From the junction file to the final table with FusionAnnotator in the chain | 20 cases, 226 candidates, 28 fusions: no difference | 120 cases, 1 445 candidates, 173 fusions: no difference |

- **F146 (A3-7, tables):** the table was written by two copies of one formatter in the tests. `WriteStarFusionOutput` replaces them. A field without value, tabs and line breaks follow `DelimParser::Writer`. FFPM is the sum of two rounded terms, printed as a Perl number (`%.15g`).
- **F147 (A3-6, FusionAnnotator):** the rules are in 5.7 of the algorithm document. Values of `0` and empty text count as none, because the script tests for truth. Genes that share exactly one base have the distance 0 and no tag besides `INTRACHROMOSOMAL`. The driver runs FusionAnnotator without options, so `--full` and `--include_reciprocal` do not occur in STAR-Fusion; the second is available.
  `split /:/` breaks a contig name with a colon: two neighbours on `HLA:1` become `INTRACHROMOSOMAL[HLA:0.00Mb];LOCAL_INVERSION:1000-2000:2100-3000:[1]` (executed; deviation 18). `--full` stops with "Not a HASH reference" when the JSON of the library is an array and a tag with a position follows.
- **F148 (A3-9, coding effect):** `ref_annot.prot_info.dbm` holds nothing that the gene model and the genome do not give: per isoform the CDS (records `CDS`, `start_codon` and `stop_codon` joined), its segments with codon positions, and Pfam domains from `hmmscan --domtblout`. The frame of the first base does not come from the GTF column but from the longest open reading frame (`Longest_orf`, incomplete at both ends allowed). All of it is
  ported. `ResolveFusionTranscripts` could not serve: it follows Arriba and AGFusion, has no codon positions per segment, and lets the peptide end at the first stop codon.
  For E2, E6, E13, E18 and E20 of *EML4* joined to exon 20 of *ALK* the original says `INFRAME`, for E14, E15 and E17 `FRAMESHIFT`; the executed Arriba gives the same frames for the canonical transcripts (stored since WP13).
- **F149 (defects of the original, not reproduced):** a breakpoint without strand is taken for `-` (deviation 15; `chr1:6` with `chr2:11` gives `1-15` and `1-15`, with strands `1-6` and `7-15`); an isoform without reading frame also removes the first isoform of its gene, a random one (deviation 19); equally good effects are chosen by the order of a Perl hash (deviation 16; `PERL_HASH_SEED` 1 to 6 gives T1, T2, T2, T1, T1, T2).
- **F150 (defect of the original, reproduced by default):** `prep_genome_lib.pl` runs `hmmscan` on `ref_annot.pep.fa`, so the domain positions count amino acids, but `FusionCodingEffect.pm` compares them with the last base of the CDS part. For a fusion behind base 6 (amino acid 2) `PFAM_LEFT` lists domains at 2-5 and 3-4 as complete, and `PFAM_RIGHT` is empty although the right protein is kept from amino acid 3 on. `ConvertDomainPositions` compares amino acids.
- **F151 (correction of F33):** .NET's fixed-point format rounds exact ties to even since .NET Core 2.1 ([Standard numeric format strings](https://learn.microsoft.com/dotnet/standard/base-types/standard-numeric-format-strings)), as `sprintf` does. Executed on .NET 10.0.16 and perl 5.38.2: 302 004 numbers with 1, 2 and 4 decimals, 49 066 of them exact ties, no difference. The hand-written rounding in `PerlFixed` was not necessary and is removed.

## Audit round 3, WP30 (F152-F158)

Executed: the whole program of Arriba v2.5.1 (`harness18.cpp`; cases from 5000000 on: exons that occur twice, overlap or touch, transcript identifiers with different versions, option `-G`, irregular domain files; cases from 6000000 on: see F139 below), the unmodified scripts `convert_fusions_to_vcf.sh`, `annotate_exon_numbers.sh`,
`extract_fusion-supporting_alignments.sh` and `quantify_virus_expression.sh` of Arriba v2.5.1 (samtools 1.19.2, mawk 1.3.4) and `util/sc/starF_partition_final_by_sc.pl` of STAR-Fusion b200123 (perl 5.38.2). Generator: `fusion_scripts_oracle.py`.

| Comparison | Stored cases | Large run |
|---|---|---|
| Whole program, irregular annotation | 6 | 460 cases, 1 779 983 values: no difference. The library of before WP30 differs in 119 of the 238 cases without `-G` |
| Whole program, older ranges | 53 | 2 050 cases, 8 009 728 values: one case differs (4001173, the open order of two equal events, see WP19) |
| Whole program, rounding of F139 | 1 | 300 cases, 1 733 927 values: no difference. Without the rounding 15 cases differ (430 values) |
| Table with exon numbers | 16 | 300 cases, 2 102 lines: no difference |
| VCF, without and with exon numbers | 16 | 300 cases, 6 879 and 7 179 lines: no difference |
| VCF and exon numbers from whole runs of Arriba | - | 23 runs, 741 lines: no difference (positions in `annotate_exon_numbers.sh` compared as numbers) |
| Supporting alignments | 16 | 300 cases, 769 fusions, 5 790 alignments: no difference |
| Expression of viruses | 16 | 300 cases, 745 lines: no difference |
| Table by cell | 16 | 300 cases, 4 987 lines: no difference |

- **F152 (A3-16, exons that occur twice or overlap):** `annotation.cpp` links the exon records of a transcript (`previous_exon`, `next_exon`) and starts from the exon with the lowest start or the highest end, of several the first in the file. `fusion_transcript`, `peptide_sequence`, the isoform choice, the sites and the fragment length follow these links, so records in front of that exon are passed over.
  The library walked the sorted list of exons. It now keeps the links (`FusionTranscript.ExonRecords`) and walks them. Deviation 14 is dropped.
- **F153 (versions of transcript identifiers):** the links and the assignment of coding regions use the whole identifier (`exons_by_transcript_id`), while transcripts are merged by the identifier without version. Exon records of `T.1` and `T.2` are one transcript with two chains, and a CDS of `T.2` does not make an exon of `T.1` coding.
- **F154 (A3-10, `-G`):** `parse_gtf_features` was executed for 15 texts and 50 000 random ones (4 776 accepted; same results, compared by a checksum). `GtfFeatureNames` has its defaults and checks. An annotation without exon records under the names stops Arriba ("failed to parse GTF file, please consider using -G"); `RunArriba` throws `ArgumentException`.
- **F155 (domain file):** `get_gff3_attribute` searches the text for `gene_name=`, `gene_id=` and `Name=`. The first occurrence counts, also at the end of another name, and the value may be empty; `%` codes are decoded byte by byte. A record with `gene_id=;` finds an intergenic region of the sample, whose identifier is empty: the domain belongs to no gene but still cuts the intervals in which other domains are looked up.
  Lines with an interval that GFF3 does not allow (start below 1, or behind the end) stay in Arriba (executed) and give percentages of a wrong or, unsigned, very large length; the library skips and counts them.
- **F156 (`gene_name ""; ref_gene_name "X"`):** executed: Arriba takes the empty name, `gtf_to_gene_spans.pl` and `gtf_to_exon_gene_records.pl` take `X` (pattern `[^"]+`). `FusionGene.StarSymbol` keeps the second reading.
- **F157 (A3-8, scripts of Arriba):** ported as in 5.5 of the algorithm document. Defects of the originals: `annotate_exon_numbers.sh` compares positions as text and misses an exon at 99990-100100 (not reproduced, deviation 20); `quantify_virus_expression.sh` counts header lines as mapped reads (not reproduced, deviation 21), leaves out the last 12-mer of a read (reproduced), stops when a file with index has no viral read, and without index can end with
  code 141 after writing its complete result; `convert_fusions_to_vcf.sh` does not complement the non-template bases again for the second record of an inversion (reproduced). `draw_fusions.R` only draws and is not ported.
- **F158 (A3-17, single cells):** `starF_partition_final_by_sc.pl` is ported as `WriteStarFusionOutputByCell`. Its order of cells is that of a Perl hash, here ordinal (deviation 22).
- **F139, a whole run (A3-16):** reads of 64 bases with 24 mismatches (or 56 to 61 with 20 to 23) in a genome of 20 to 70 kb are at the edge where the quotient `g/4^(L-m)` is rounded up. `make_rounded` puts one such read into a run with `-V 0`. In 6000238 Arriba keeps 48 fragments behind `filter_mismatches`, the unrounded formula 49, and the output files differ; the case is stored.

## Audit round 4, WP33 (F173, F175, F177, F178)

Executed: `util/sc/starF_partition_final_by_sc.pl` followed by `util/column_exclusions.pl <table> JunctionReads,SpanningFrags` of STAR-Fusion b200123, as the driver `STAR-Fusion` runs them (line 789); `parse_pfam` of `fusion_to_coding_region_effect.pl` (perl 5.38.2).

- **F177 (abridged table by cell):** 16 stored cases (key `abridged` of `fusion_scripts_oracle.jsonl.gz`), all lines equal. The other values of the 64 stored cases are the same as before the generator was extended.
- **F178 (`parse_pfam`):** Perl's `split` drops empty fields at the end of a line and keeps one at the start, so a line that ends in spaces has fewer columns than `Regex.Split` finds, and the limit of 22 columns is reached later. Ten lines were read by the executed function.
- **F175 (limits of the virus table):** `quantify_virus_expression.sh` checks nothing. A negative `MAX_SHARED_KMERS` acts as 0 there, because a strain is compared only when it shares a word; the library removed such strains. Limits below 0 are refused now.
- **F173 (records of a reader):** no source; `SequenceIO.ReadSam` gave its records once, and a second loop over them saw none, so `QuantifyArribaVirusExpression` after `RunArriba` counted zero reads.
