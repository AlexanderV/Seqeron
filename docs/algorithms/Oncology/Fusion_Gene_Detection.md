# Fusion Gene Detection

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-FUSION-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Implemented (STAR-Fusion from `Chimeric.out.junction` to the final table: `PredictStarFusionCandidates` and `DetectFusions`; Arriba rules; in `DetectFusions` alone the genome-bound filters are predicates of the caller; 13 Arriba event-level filters, 10 record-level filters, coverage/recover/blacklist/in_vitro/spliced stages, the three viral-contig filters, genomic support, confidence and mismappers ported, see 5.5; Arriba from SAM records to the list of events: `RunArriba`, and its two output files: `WriteArribaOutput`) |
| Last Reviewed | 2026-09 (B23 review) |

## 1. Overview

A gene fusion joins two genes via a breakpoint; in RNA-seq it is supported by two read classes: split
(junction-spanning) reads and discordant (spanning) mate-pairs [1][4]. `DetectFusions` takes the supporting-read
counts of each candidate breakpoint and runs the filter cascade of STAR-Fusion on them (support, selection per
breakpoint, read-assignment EM, minor isoforms, sequence similarity, promiscuity, annotation, RT artifacts, FFPM),
with optional Arriba rules in between. It reports the support, the score and the reading frame (in-frame,
out-of-frame, stop-codon or unknown) of every candidate that passes [3][5]. It is a deterministic, threshold-driven
detector, not a probabilistic model. The candidates come from `PredictStarFusionCandidates`, which makes them from the chimeric alignments of STAR as STAR-Fusion does (5.6), or from another caller.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A fusion transcript is produced when sequence from one gene is joined to sequence from another gene at a
breakpoint. RNA-seq evidence for a fusion is of two kinds: **split reads** — "reads with two segments
aligning in a noncontiguous fashion" — and **discordant mates** (a.k.a. spanning/bridge reads) —
"paired-end reads originating from the same fragment but with the mates aligning in a nonlinear way" [4].
The gene to which the longer segment of a split read aligns is its **anchor** [5].

### 2.2 Core Model

For a candidate with split-read counts anchored in the 5' and 3' partners (`split_reads1`, `split_reads2`)
and discordant mate-pairs (`discordant_mates`):

- **Total support** = `split_reads1 + split_reads2 + discordant_mates` [5].
- **Junction reads** = `split_reads1 + split_reads2` (the split/junction-spanning class) [2].
- **Detection rule** (STAR-Fusion `util/STAR-Fusion.filter`, defaults MIN_JUNCTION_READS=1, MIN_SUM_FRAGS=2, MIN_SPANNING_FRAGS_ONLY=5) [3]
  with J = junction reads, S = spanning fragments. Stage order of `main`: `sort_fusions`, **`merge_neighboring_nonref_splice`**, `sort_fusions`, support filter, per-breakpoint selection, read-assignment EM, `sort_fusions`, `remove_minor_nonref_isoforms` (+ EM again when one was removed).
  `merge_neighboring_nonref_splice` (`AGGREGATE_NOVEL_JUNCTION_DIST` = 5, `FusionFilterOptions.AggregateNovelJunctionDist`, negative = off): non-reference-splice fusions of the same name
  (groups in byte order of the name, each re-sorted) are merged greedily into the best-scoring one when both `LeftBreakpoint` and `RightBreakpoint` coordinates (`(split /:/)[-2]`, chromosome not compared, as in the tool)
  differ by at most the distance; junction-read ids are unioned, spanning fragments are unioned minus all junction reads, J and S become the set sizes (the merged call carries J in `SplitReads5Prime`), LDAS is taken from the subsumed fusion unless the kept one is YES, the score is recomputed. It needs `FusionCandidate.JunctionReadIds` / `SpanningFragmentIds` (the `JunctionReads` / `SpanningFrags` columns); a candidate without id sets is never merged (the Perl columns are mandatory, so this is a deviation for callers without read ids). A candidate is then dropped when, in this order:
  1. `J + S < MIN_SUM_FRAGS`;
  2. non-reference splice and `J < MIN_NOVEL_JUNCTION_SUPPORT (3)`;
  3. `J < MIN_JUNCTION_READS` (unless `fusion_has_junction_reads_exception` lists `A--B`: built-in CTAT human `AnnotFilterRule.pm` rule `^IGH.*--CRLF2$` / `^CRLF2--IGH`, `OncologyAnalyzer.HasJunctionReadsException`; `FusionFilterOptions.JunctionReadsException` overrides it, `_ => false` disables it);
  4. `J = 0` and `S < MIN_SPANNING_FRAGS_ONLY`;
  5. `S = 0`, `--require_LDAS` (default 1, `FusionFilterOptions.RequireLdas`) and `LargeAnchorSupport` not `YES_LDAS` (`FusionCandidate.LargeAnchorSupport`; an absent value does not match `/YES/i` in Perl and is therefore dropped).
  Then `select_highest_scoring_fusion_per_breakpoint` (default on, `SingleFusionPerBreakpoint`): per `LeftBreakpoint`/`RightBreakpoint` pair only the first fusion in score order survives (candidates without breakpoint strings are never collapsed).
  Then the read-assignment EM (`PerlLib/FusionEM.pm`, run by `EM_assign_reads_and_penalize_multimaps`; `FusionFilterOptions.ApplyReadAssignmentEm`, default on; `--skip_EM` turns it off): every candidate carrying `JunctionReadIds` / `SpanningFragmentIds` is a fusion isoform (`name::geneA::brkptA::geneB::brkptB`, junction ids with a trailing `/1` `/2` stripped); reads are grouped into compatibility classes (the set of isoforms a read supports), the class counts start split 1/n, and the kallisto-style EM (expression = assigned counts / total reads) runs until the log likelihood gains less than 1e-4 (at most 1001 rounds); each read is then credited fractionally, by the final relative expression, to `est_J` (a junction read of the isoform) or `est_S`; both are rounded as `sprintf("%.2f")` (exact ties to even, as glibc; `PerlFixed`). From here on `est_J`/`est_S` replace J and S in `score_fusion`, the blast and promiscuity scores, the promiscuity percentages and FFPM (`incorporate_FFPM_into_final_report.pl` reads `est_J`/`est_S`), while the reported `JunctionReads`/`DiscordantMates`, the RT-artifact order and `TotalSupport` keep the integer counts; `FusionCall.EstimatedJunctionReads/EstimatedSpanningFragments` expose them. After the following `sort_fusions` (with the est-based score), `remove_minor_nonref_isoforms` (`--min_alt_pct_junction`, `FusionFilterOptions.MinAltPctJunction` = 10; applies to every isoform of one fusion name): isoforms sorted by est_J, est_S descending (`reverse sort`), the first of a name is dominant, a later one with `est_J / dominant * 100 < 10` is removed (a dominant est_J of 0 is replaced by the next isoform seen); when any was removed the EM is rerun on the survivors (the list is not re-sorted). Not re-applied: the support filter (a fusion may keep est_J = est_S = 0.00, as in the tool). The per-read multi-mapping counts parsed by `parse_read_mapping_counts` (column 10 / last column of `Chimeric.out.junction`) are passed to the EM function but never read by it (verified in `util/STAR-Fusion.filter`: the only uses of `%read_mapping_counts` are the parse and the two call sites), so no multi-mapping input exists here. Deviations: candidates without read-id sets do not take part and keep integer J/S (the tool's id columns are mandatory); candidates with identical isoform names pool their ids (the Perl `confess`es or silently overwrites); with the EM off (`--skip_EM`) the Perl `incorporate_FFPM_into_final_report.pl` reads the `NA` est columns as 0 (FFPM 0, then `min_FFPM` drops everything unless `--skip_FFPM`), here FFPM is computed from the integer counts; a promiscuity division by zero (`max_partner_support = 0`, Perl dies) yields NaN and keeps the pair.
  At the defaults a junction-free candidate is therefore always dropped; the spanning-only floor acts only with `MinJunctionReads = 0`.
  Then `blast_filter.pl` (when `ArePartnersParalogs` is given): sorted by `4J+S` (`J+S` for non-reference splices), every fusion A--B is removed when A, B are similar (`examine_seq_similarity`: pair listed as A--B or B--A), or when B is similar to a partner B' of A (or A to a partner A' of B) seen earlier in this order -- whether kept or removed -- and the two genes do not overlap on the genome (`Gene_overlap_check::are_genes_overlapping`: same chromosome, `lendA < rendB && rendA > lendB`, from `GeneSpanLookup`; no lookup = `--exclude_loci_overlap_check`; a gene without a stored span: see 3.3); a gene pair already approved skips all checks. Then optional Arriba `min_support` / `marginal_read_through`, STAR-Fusion promiscuity filter
  (max 10 partners, 20 % of dominant support, 100 kb locus re-count when gene spans are supplied), then the driver stages in the order of
  `STAR-Fusion`: FFPM column (only when the fragment total is known; FFPM = round4(J/N*1e6) + round4(S/N*1e6)), annotation filter, RT-artifact filter, `min_FFPM` >= 0.1.
  - **Annotation filter** (`FusionFilterOptions.ApplyAnnotationFilter`, default on; `--no_annotation_filter`): CTAT `AnnotFilterRule::examine_fusion_prediction` (`ExamineFusionPrediction`). Free-pass tags in `FusionCandidate.Annotations` (Mitelman, chimerdb_omim, chimerdb_pubmed, ChimerKB, ChimerPub, HaasMedCancer; unanchored substring) retain the fusion; otherwise red-herring tags (GTEx_recurrent_StarF2019, BodyMap, DGD_PARALOGS, HGNC_GENEFAM, Greger_Normal, Babiceanu_Normal, ConjoinG), a `chrM:` breakpoint, `HLA` in the name or an `IG[HKVL]--IG[HKVL]` pair reject it. Without annotations the name/breakpoint rules still act.
  - **RT-artifact filter** (`ApplyRtArtifactFilter`, default on; `--no_RT_artifact_filter`): `util/filter_likely_RT_artifacts.pl` (`FilterLikelyRtArtifacts`). Rows sorted by J descending (this is also the output order); pass iff `LeftBreakDinuc+RightBreakDinuc` in GTAG/GCAG/ATAC (upper-cased), or the name contains `@`, or the annotations contain a free-pass tag as a whole word, or the name matches `IGH|DUX4`, or `HasJunctionReadsException`; a failing name rejects all its later rows unless it already passed. Dinucleotides come from `PredictStarFusionCandidates` or from the caller (`FusionCandidate.LeftBreakDinuc/RightBreakDinuc`, `?` when there are no junction reads, which fails exactly like the Perl). Deviation: when no candidate carries both dinucleotides the Perl script cannot run (its column is mandatory), so the stage is skipped; a single candidate lacking them is kept.
- **Score / order**: `4J + S` (x0.5 for every splice type but `ONLY_REF_SPLICE`, i.e. for a non-reference splice and for a candidate without junction reads), descending; ties as `sort_fusions` (`reverse sort`): breakpoint A then B descending, then fusion name, left gene, right gene ascending (byte order). This order only governs the early stages. The output order is that of the last reordering stage: `blast_filter.pl` and `promiscuity_filter.pl` each re-sort (`reverse sort` on 4J+S, J+S for non-reference splices in blast, then fusion name descending-then-reversed, ties in reverse input order; no 0.5 penalty), and the RT-artifact filter finally orders by J descending.
- **Reading frame** [5][6][7]: Arriba classifies the fusion peptide (`ClassifyFusionPeptide`, port of `is_in_frame`: `stop-codon`,
  `in-frame` iff an in-CDS-frame residue exists on both sides, else `out-of-frame`, `.` = unknown). Without a peptide the closed form is used:
  the breakpoint sites and the coding bases on both sides decide, first rule first (`AnalyzeBreakpoint`, ONCO-FUSION-003):
  1. 5' breakpoint in the 5'UTR: unknown.
  2. 5' breakpoint in the 3'UTR, or at any site but CDS with the stop codon retained: `stop-codon`.
  3. Any other intergenic 5' breakpoint, or a reported non-CDS 5' site with no coding base before it: unknown.
  4. 3' breakpoint in the 3'UTR, 0 to 2 retained 3' coding bases, or an intergenic 3' breakpoint without at least 3 known ones: `out-of-frame`.
  5. Coding quantities absent or invalid: unknown. Fewer than 3 coding bases of the 5' partner: `out-of-frame`.
  6. Otherwise in-frame iff `(fivePrimeCodingBases − threePrimeStartPhase) mod 3 == 0`, i.e. the 3' partner stays in codon phase
     (codons are read in triplets; three reading frames exist, selected modulo 3), else `out-of-frame`.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Reported fusions have gene5p ≠ gene3p | A gene is not fused with itself (Registry invariant; same-gene candidates are skipped) |
| INV-02 | TotalSupport = split_reads1 + split_reads2 + discordant_mates | Arriba total-support definition [5] |
| INV-03 | Reported ⇒ total ≥ MIN_SUM_FRAGS ∧ (junction ≥ MIN_JUNCTION_READS ∨ the pair has the junction-reads exception) ∧ (junction > 0 ∨ discordant ≥ MIN_SPANNING_FRAGS_ONLY) ∧ (reference splice ∨ junction ≥ MIN_NOVEL_JUNCTION_SUPPORT) | `remove_fusions_with_insufficient_support` [3]; the counts are those after neighbouring non-reference splices are merged |
| INV-04 | Results ordered as the STAR-Fusion pipeline orders them: 4J+S descending (name ascending) after `promiscuity_filter.pl`, J descending after the RT-artifact filter | `promiscuity_filter.pl`, `filter_likely_RT_artifacts.pl` [3] |
| INV-05 | Without a peptide: InFrame ⇒ (fivePrimeCodingBases − threePrimeStartPhase) mod 3 == 0 ∧ fivePrimeCodingBases ≥ 3 ∧ the 3' partner does not retain a known number below 3 of coding bases. The converse holds when no rule 1-5 of section 2.2 applies | Arriba `is_in_frame` needs a residue in frame on both sides [5]; codon phase modulo 3 [6][7] |

### 2.5 Comparison with Related Methods (Optional)

| Aspect | This unit (`DetectFusions`) | Full STAR-Fusion / Arriba |
|--------|----------------------------------------|----------------------------|
| Input | Per-candidate read counts (and, for the EM and the merge of neighbouring breakpoints, read names), as `PredictStarFusionCandidates` makes them from STAR's `Chimeric.out.junction` | STAR-Fusion: the reads or `Chimeric.out.junction`; Arriba: SAM/BAM (here `RunArriba`) |
| FFPM/abundance normalization | Optional (needs fragment total) | Always |
| Frame call | Arriba peptide rule if peptide given, else sites, coding bases and codon phase | Peptide from assembled transcript |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| candidates | IEnumerable&lt;FusionCandidate&gt; | required | Candidate breakpoints with per-class read counts (fields below) | non-null; symbols and read names non-null; non-negative counts whose sum fits `int`; sites defined |
| thresholds | FusionDetectionThresholds? | 1 / 2 / 5 | `MinJunctionReads`, `MinSumFrags`, `MinSpanningFragsOnly` | not negative; `default(FusionDetectionThresholds)` is 0 / 0 / 0, "no minimum support" |
| options | FusionFilterOptions? | STAR-Fusion defaults | Parameters and data of the later stages (fields below) | `default(FusionFilterOptions)` (every field zero) counts as "not given" |

Fields of `FusionCandidate` besides the two gene symbols and the three read counts; all are optional:

| Field | Default | Used by |
|-------|---------|---------|
| FivePrimeCodingBases, ThreePrimeStartPhase, ThreePrimeCodingBases | -1 (unknown) | reading frame |
| Site5Prime, Site3Prime, FivePrimeStopCodonRetained | null, null, false | reading frame |
| FusionPeptide | null | reading frame; takes precedence over all of the above |
| Geometry | null | `IsReadThrough`, Arriba `marginal_read_through` and `homologs` |
| NonReferenceSplice, LargeAnchorSupport | false, null | support rules 2 and 5, score |
| NoJunctionReadsIdentified | false | score; `SpliceType` `NO_JUNCTION_READS_IDENTIFIED`, a gene pair with spanning fragments only |
| LeftBreakpoint, RightBreakpoint | null | selection per breakpoint, sort order, merge, EM, `chrM` rule |
| JunctionReadIds, SpanningFragmentIds | null | merge of neighbouring breakpoints, EM |
| LeftGene, RightGene | null = the gene symbol | sort order (last keys), isoform name of the EM |
| Annotations | null | annotation filter, RT-artifact filter |
| LeftBreakDinuc, RightBreakDinuc | null | RT-artifact filter |
| ArribaEValue | 0 | tie-breaker of the opt-in `homologs` stage |
| LeftBreakEntropy, RightBreakEntropy | null | not used, carried to the call |

Fields of `FusionFilterOptions`:

| Field | Default | STAR-Fusion / Arriba option |
|-------|---------|-----------------------------|
| TotalRnaSeqFragments, MinFfpm | 0 (FFPM not computed), 0.1 | fragment total of the sample (`StarChimericJunctionFile.TotalFragments`, from the last line of `Chimeric.out.junction`), `--min_FFPM` |
| MaxPromiscuity, MinPctDominantPromiscuity | 10, 20 | `--max_promiscuity`, `--min_pct_dom_promiscuity` |
| JunctionReadsException | null = CTAT human rule | `fusion_has_junction_reads_exception` |
| ArePartnersParalogs | null = stage off | `blast_pairs.idx` |
| GeneSpanLookup | null = no overlap check, no locus count | `ref_annot.gtf.gene_spans`; `GetFusionGeneSpans` makes the spans from an annotation |
| MinNovelJunctionSupport, RequireLdas | 3, true | `--min_novel_junction_support`, `--require_LDAS` |
| SingleFusionPerBreakpoint, AggregateNovelJunctionDist | true, 5 | `select_highest_scoring_fusion_per_breakpoint`, `AGGREGATE_NOVEL_JUNCTION_DIST` |
| ApplyReadAssignmentEm, MinAltPctJunction | true, 10 | `--skip_EM`, `--min_alt_pct_junction` |
| ApplyAnnotationFilter, ApplyRtArtifactFilter | true, true | `--no_annotation_filter`, `--no_RT_artifact_filter` |
| ArribaMinSupport, ApplyArribaMarginalReadThrough | 0 (off), false | Arriba `-S`, `marginal_read_through` |
| ArribaGeneSequence, ArribaMaxHomologIdentity | null (off), 0.3 | Arriba `homologs`, `-L` |
| FusionAnnotator | null = `Annotations` as given | the step `FusionAnnotator` of the driver, for fusions without annotations; `AnnotateFusion` (5.7) |

### 3.2 Output / Return Value

`IReadOnlyList<FusionCall>`, in the order of the last reordering stage (INV-04). Fields of `FusionCall`:

| Field | Type | Description |
|-------|------|-------------|
| Gene5Prime, Gene3Prime | string | The two partners |
| JunctionReads | int | split_reads1 + split_reads2 |
| DiscordantMates | int | Spanning fragments |
| TotalSupport | int | split_reads1 + split_reads2 + discordant_mates |
| ReadingFrame | enum | InFrame / OutOfFrame / StopCodon / Unknown |
| Score | double | 4J + S, halved for a non-reference splice or without junction reads; from est_J and est_S when the EM ran |
| Ffpm | double | NaN when the fragment total is not known |
| IsReadThrough | bool | Arriba's "deletion/read-through": both breakpoints on one contig, the retained parts lie outside them (lower one `Downstream`, upper one `Upstream`), distance below 400 kb. It does not tell a read-through transcript from a deletion; false without geometry |
| LeftBreakpoint, RightBreakpoint | string? | As in the candidate |
| EstimatedJunctionReads, EstimatedSpanningFragments | double | est_J, est_S; NaN when the candidate took no part in the EM |
| Candidate | FusionCandidate? | The row behind the call with every other column (splice type, gene ids, read names, anchor support, dinucleotides, entropies, annotations, geometry). A row made by merging neighbouring breakpoints is in no input |

The columns of STAR-Fusion's table can be written from the calls alone: `#FusionName` = the two genes joined by `--`, `est_J` and `est_S` with 2 decimals, `FFPM` with 15 significant digits, `SpliceType`, `LeftGene`, `LargeAnchorSupport`, the dinucleotides, the entropies and
`annots` from `Candidate`, `JunctionReads` and `SpanningFrags` as the sorted names in `Candidate` joined by a comma. The test `OncologyAnalyzer_StarFusionTable_Tests` writes the table this way for 12 runs of the original scripts and finds no difference.

### 3.3 Preconditions and Validation

- `DetectFusions(null, …)` throws `ArgumentNullException`. Empty input returns an empty list.
- Thresholds and options: counts, percentages and FFPM must be finite and not negative, `ArribaMaxHomologIdentity` between 0 and 1, otherwise `ArgumentOutOfRangeException`. STAR-Fusion accepts negative numbers, which act like 0. Percentages above 100 are possible, and `AggregateNovelJunctionDist` may be negative.
- A candidate with a null symbol or a null read name throws `ArgumentException`, one with an undefined `BreakpointSite` `ArgumentOutOfRangeException`. An empty symbol is accepted.
- A candidate with a negative supporting-read count, or with counts that add up to more than 2 147 483 647, throws `ArgumentException`. `ComputeTotalSupport` throws `OverflowException` for the latter.
- When `GeneSpanLookup` is given and a decision needs the span of a gene that has none, `ArgumentException` names the gene. The original stops there too (`confess "Error, no gene span info stored for gene ..."` in `Gene_overlap_check.pm`). Two cases need a span: a partner of a
  gene with more than `MaxPromiscuity` partners, and an alternate partner that is similar to the current one. The original also stops for partners whose span it reads without using it, so a run can finish here where the original does not; the spans cannot change its result.
- `default(FusionFilterOptions)` runs no constructor, so every field is zero. Taken literally it would allow no partner at all (`MaxPromiscuity` 0) and drop every call. It is therefore treated as "no options given". As soon as one field is set the values are used as they are; start from
  `new FusionFilterOptions()` to change single fields.
- Same-gene candidates (gene5p == gene3p, case-insensitive) are skipped (not a fusion).
- `IsInFrame` throws `ArgumentOutOfRangeException` for a negative base count or a phase outside {0,1,2}. When the coding quantities are absent (-1), `DetectFusions` reports the reading frame as `Unknown` unless the sites alone decide it.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate the input (non-null; non-negative counts without overflow) and skip candidates with gene5p == gene3p.
2. Merge neighbouring non-reference splices of one fusion name.
3. Apply the support rules, then keep the best-scoring fusion per breakpoint pair.
4. Assign shared reads to isoforms (EM) and remove minor isoforms.
5. Remove fusions of similar genes and of promiscuous partners (between them the optional Arriba `min_support`, `marginal_read_through` and `homologs`).
6. Compute FFPM, annotate the fusions (optional), then apply the annotation, RT-artifact and FFPM filters.
7. Resolve the reading frame of each remaining fusion and return the calls in the order of the last reordering stage.

Section 2.2 gives the rule of every stage.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

| Constant | Value | Source |
|----------|-------|--------|
| MIN_JUNCTION_READS | 1 | STAR-Fusion source [3] |
| MIN_SUM_FRAGS | 2 | STAR-Fusion source [3] |
| MIN_SPANNING_FRAGS_ONLY | 5 | STAR-Fusion source [3] |
| MIN_NOVEL_JUNCTION_SUPPORT | 3 | STAR-Fusion source [3] |
| AGGREGATE_NOVEL_JUNCTION_DIST | 5 | STAR-Fusion source [3] |
| min_alt_pct_junction | 10 | STAR-Fusion source [3] |
| max_promiscuity / min_pct_dom_promiscuity | 10 / 20 | STAR-Fusion source [3] |
| min_FFPM | 0.1 | STAR-Fusion source [3] |
| Junction-read weight in the score | 4 | `score_fusion` [3] |
| CodonLength | 3 | Reading frame read in triplets [7] |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| DetectFusions, no read names, no paralog table | O(n log n) + O(sum over the genes of partners²) | O(n) | sorts of n candidates; the promiscuity count compares the partners of a gene |
| Read-assignment EM | O(rounds × (reads + sum of the class sizes)) | O(read names) | at most 1001 rounds |
| IsInFrame / ComputeTotalSupport | O(1) | O(1) | arithmetic |
| PredictStarFusionCandidates | O(E log E) for the E exons; per aligned block a binary search and the exons from the first one that can reach it; per breakpoint the spanning fragments of its gene pair | O(E + reads) | |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Fusions.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs)

- STAR-Fusion before its filters ([OncologyAnalyzer.StarFusionPredict.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.StarFusionPredict.cs), see 5.6): `ReadStarChimericJunctions(lines)`, `PredictStarFusionCandidates(junctions, annotation, options)`, `GetFusionGeneSpans(annotation)`.
- `OncologyAnalyzer.DetectFusions(IEnumerable<FusionCandidate>, FusionDetectionThresholds?, FusionFilterOptions?)`: the filter cascade.
- STAR-Fusion after its filters (see 5.7): `BuildFusionAnnotationLibrary(annotation, keyPairLines, blastPairLines)` and `AnnotateFusion(name, library)` ([OncologyAnalyzer.StarFusionAnnotation.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.StarFusionAnnotation.cs)),
  `PredictStarFusionCodingEffects(call, annotation, reference, options)` and `ReadPfamDomainTable(lines)` ([OncologyAnalyzer.StarFusionCodingEffect.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.StarFusionCodingEffect.cs)),
  `WriteStarFusionOutput(writer, calls, options)` and, for single cells, `WriteStarFusionOutputByCell(writer, calls)` ([OncologyAnalyzer.StarFusionOutput.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.StarFusionOutput.cs)).
- `OncologyAnalyzer.ClassifyFusionPeptide(string?)`: Arriba's reading frame from the peptide.
- `OncologyAnalyzer.IsInFrame(int, int)`: codon-phase test only (rule 6 of the frame rules in 2.2).
- `OncologyAnalyzer.ComputeTotalSupport(FusionCandidate)`: split1 + split2 + discordant.
- Arriba event-level filters ([OncologyAnalyzer.ArribaFilters.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ArribaFilters.cs)): `IsArribaHomolog`, `FilterArribaHomologs`, `MergeAdjacentFusions`, `EstimateExpectedFusions`, `FilterArribaRelativeSupport`, `FilterArribaNonCodingNeighbors`, `FilterArribaIntragenicBothExonic`, `FilterArribaMinSupport`, `FilterArribaBothIntronic`, `SelectMostSupportedBreakpoints`, `RecoverManySpliced`, `FilterArribaShortAnchor`, `FilterArribaEndToEnd`, `RecoverIsoforms`, `IsLowEntropyFragment`; opt-in homolog stage of `DetectFusions` via `FusionFilterOptions.ArribaGeneSequence`.
- Arriba genomic support and confidence ([OncologyAnalyzer.ArribaGenomicSupport.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ArribaGenomicSupport.cs)): `ParseArribaGenomicBreakpoints`, `MarkArribaGenomicSupport`, `AssignArribaConfidence`, `FilterArribaNoGenomicSupport`, `RecoverArribaGenomicSupport`; mismappers ([OncologyAnalyzer.ArribaMismappers.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ArribaMismappers.cs)): `ArribaKmerIndex`, `FilterArribaMismappers`.
- Arriba as a whole ([OncologyAnalyzer.ArribaPipeline.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ArribaPipeline.cs)): `RunArriba(assembly, annotation, alignments, chimericAlignments, options)`, `ArribaOptions`; its reader ([OncologyAnalyzer.ArribaChimericReads.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ArribaChimericReads.cs)): `ReadArribaChimericAlignments`.
- The output files of Arriba ([OncologyAnalyzer.ArribaOutput.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ArribaOutput.cs), [OncologyAnalyzer.ArribaFusionTranscript.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ArribaFusionTranscript.cs)): `WriteArribaOutput(writer, run, discarded)`, `GetArribaOutputRows(run, discarded)` with `ArribaOutputRow`, `GetArribaFusionType`, `ArribaOutputHeader`.
- The scripts of Arriba for its results ([OncologyAnalyzer.ArribaScripts.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ArribaScripts.cs)): `WriteArribaVcf`, `AnnotateArribaExonNumbers`, `GetArribaSupportingAlignments`, `QuantifyArribaVirusExpression`; `GetArribaOutputLines(run)` makes the table that the first two read.

### 5.2 Current Behavior

There are two paths. STAR-Fusion: `ReadStarChimericJunctions` reads the chimeric alignments of STAR, `PredictStarFusionCandidates` maps them to genes and counts them per breakpoint, `DetectFusions` filters these candidates (or those of
another caller). Arriba: `RunArriba` starts from the alignments (SAM records), a gene annotation and the genome, and does this work itself; see "From SAM records to the list of events" in 5.5 and the example in 7.1.
The two are separate: the events of `RunArriba` do not go through the STAR-Fusion cascade. No suffix tree is used: the STAR-Fusion path works on coordinates, counts, names and sets of read names and searches
no substrings, so the repository suffix tree does not apply. `ReadingFrame` is `Unknown`, never guessed, when the quantities
it needs are unset.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Total support = split_reads1 + split_reads2 + discordant_mates [5].
- STAR-Fusion thresholds: MIN_JUNCTION_READS=1, MIN_SUM_FRAGS=2, MIN_SPANNING_FRAGS_ONLY=5 [3].
- Reading frame from the peptide (`is_in_frame`), or from sites, coding bases and codon phase [5][6][7]; the second form gives the call of the executed Arriba for 11 832 of 11 994 synthetic fusions, the other 162 depend on the sequence at the junction.
- The whole cascade of 2.2 with the defaults of 4.2 [3].
- The scripts of STAR-Fusion before the filters: `map_chimeric_reads_to_genes`, `handle_multimapping_reads`, `predict`, and `append_breakpoint_junction_info.pl` (5.6) [3].
- FusionAnnotator, `--examine_coding_effect` and the output tables of STAR-Fusion (5.7) [3].
- gene5p ≠ gene3p (a gene is not fused with itself).

**Caller-supplied (cannot be computed from per-candidate counts):**

- Genome-lib junction-reads exception for non-human libraries — override `FusionFilterOptions.JunctionReadsException` (the human CTAT rule is built in; `AnnotFilterRule.pm` is publicly retrievable at `data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB/AnnotFilterRule.pm`).
- Paralog / sequence-homology pair table (STAR-Fusion `blast_pairs.idx`, built by `prep_genome_lib.pl` with BLAST; the tool never runs BLAST at run time) — predicates `StarFusionPredictOptions.AreGenesSimilar` and `ArePartnersParalogs`, consulted in both orders; the full `blast_filter.pl` alternate-partner logic is implemented around it (see 2.2).
- Gene spans for the promiscuity locus re-count and the blast gene-overlap exemption — `GeneSpanLookup` (`ref_annot.gtf.gene_spans`; from an annotation with `GetFusionGeneSpans`); a missing span stops the run when a decision needs it (3.3).
- Regions of two genes with similar sequence (`trans.blast.align_coords`, from the same BLAST run) — `StarFusionPredictOptions.SimilarRegions`.
- Library annotations of genes and fusions (`fusion_annot_lib.gz` of the CTAT genome library: Mitelman, ChimerDB, normal-tissue lists and others) and Pfam domains (`PFAM.domtblout.dat.gz`) — text lines for `BuildFusionAnnotationLibrary` and `ReadPfamDomainTable` (5.7).
- Arriba peptide (`FusionPeptide`) requires the assembled fusion transcript; the rule on sites and coding bases is the fallback.

**Not implemented:**

- STAR-Fusion's FusionInspector and the building of the genome library itself (BLAST, `hmmscan`); **users should rely on:** the original programs. FusionInspector reads the table that `WriteStarFusionOutput` writes.
- The JSON output of FusionAnnotator (`--full`), which STAR-Fusion does not use; `FusionAnnotationLibrary.GetComplexAnnotation` returns the text of the library.
- Alignment of the reads and the binary formats BAM and CRAM; **users should rely on:** STAR with the options that Arriba recommends, and `samtools view -h` for the SAM text that `SequenceIO.ReadSam` reads.
- The figures of Arriba (`draw_fusions.R`): plotting of the rows, domains and coverage that the library returns, not an algorithm; **users should rely on:** this script, which reads the file that `WriteArribaOutput` writes.
- The programs around Arriba's other scripts (5.5, "The scripts for the results"): `samtools sort` and `index` of the BAM files that `extract_fusion-supporting_alignments.sh` makes, and `samtools idxstats`. The library returns the sorted records and counts them itself.

Known-fusion lookup and the analysis of a breakpoint and its protein are separate units, ONCO-FUSION-002 and ONCO-FUSION-003.

### 5.5 Arriba candidate-level filters: triage (review 2026-09, B23 WP8, A1-9 / A1-11 / A1-33)

Arriba (v2.5.1, `source/arriba.cpp`) is a chain of filters; the order below is the one of `main()` (read-level filters first, then event-level filters). "Done" = ported
line by line and checked against the **executed** C++ (g++ -O1, htslib `sam.h` stubbed; oracle files `tests/.../TestData/Oncology/arriba_event_filters_oracle.tsv.gz`, `arriba_low_entropy_oracle.tsv.gz`);
the event-level ports take events in the iteration order of Arriba's `fusions_t` (`unordered_map`) wherever the C++ result depends on it (`homologs` second stage, `select_best` ties,
`estimate_expected_fusions` partner sets, `recover_isoforms`). Genes, exons, fragments with their genes, and events come from the functions of WP17 ("From alignments to events" below)
or from the caller, who also supplies the alignments, the sequence strings, the coverage, and the breakpoint and blacklist lines. `RunArriba` ("From SAM records to the list of events" below) calls all of them in this order.

| # | Arriba filter (source) | Needs | Status |
|---|---|---|---|
| 1 | `duplicates` (`filter_duplicates.cpp`) | per-fragment mate coordinates, BAM duplicate flag | **done** (WP9: `FilterArribaDuplicates`, own and external marking) |
| 2 | `uninteresting_contigs` (`filter_uninteresting_contigs.cpp`) | contig names / interesting-contig mask | **done** (WP9: `FilterArribaUninterestingContigs`, mask supplied by the caller) |
| 3 | `viral_contigs`, `top_expressed_viral_contigs`, `low_coverage_viral_contigs` | per-contig mapped-read counts (`mapped_viral_reads_by_contig`), the coverage windows, contig sequences (lengths and 12-mers of `assembly`), contig masks | **done** (WP10: `FilterArribaViralContigs`, `FilterArribaTopExpressedViralContigs`, `FilterArribaLowCoverageViralContigs`; the earlier 'blocked' verdict was wrong: counts, windows and sequences are plain caller inputs, the 93 MB viral FASTA is only a source of sequences and is not embedded) |
| 4 | `read_through` (`filter_proximal_read_through.cpp`) | mate coordinates, gene bounds | **done** (`FilterArribaReadThrough`, WP17; `IsProximalReadThroughFragment` for one fragment) |
| 5 | `inconsistently_clipped` (`filter_inconsistently_clipped.cpp`) | mate1 / split-read coordinates (the C++ needs no reference bases) | **done** (WP9: `FilterArribaInconsistentlyClipped`) |
| 6 | `homopolymer` | read bases at the breakpoint (not the reference) + exon index | **done** (WP9: `FilterArribaHomopolymer`, `ArribaExonIndex.IsBreakpointSpliced`) |
| 7 | `small_insert_size`, `long_gap` | mate/CIGAR geometry | **done** (WP9: `FilterArribaSmallInsertSize`, `FilterArribaLongGap`) |
| 8 | `same_gene`, `hairpin` | mate geometry and the gene sets of the alignments (the exon index and `max_mate_gap` arguments of the C++ are unused) | **done** (WP9: `FilterArribaSameGene`, `FilterArribaHairpin`) |
| 9 | `mismatches` | read alignments, reference sequence, binomial test | **done** (WP9: `FilterArribaMismatches`; reference supplied as contig strings) |
| 10 | `low_entropy` | read sequence, soft-clips | **done** (`FilterArribaLowEntropy`, WP17; `IsLowEntropyFragment` for one fragment, 1 500 executed fragments) |
| 11 | `merge_adjacent` | counts, coordinates; internal tandem duplications: read lists | **done** (`MergeAdjacentFusions`, incl. ITD fuzzy merge; WP15: the read lists of merged ITDs are appended) |
| 12 | `multimappers` | per-read alignment scores, read lists per fusion, exon index, reference | **done** (WP9: `FilterArribaMultimappers`; events carry `SplitReadList1/2`, `DiscordantMateList`) |
| 13 | e-value (`estimate_expected_fusions`) | counts, gene exonic length / partner structure, mapped reads, spliced distance | **done** (`EstimateExpectedFusions`, single-precision arithmetic and the unsigned wrap of `supporting_reads()-2` reproduced bit-for-bit) |
| 14 | `non_coding_neighbors` | gene coding flag, read-through geometry | **done** |
| 15 | `intragenic_exonic` | geometry, exon flags, spliced distance | **done** (spliced distance from the `ArribaExonIndex`, WP17, or from a callback) |
| 16 | `min_support` | counts | **done** (`FilterArribaMinSupport`; `PassesArribaMinSupport` is the same rule) |
| 17 | `relative_support` | e-value, counts | **done** (`FilterArribaRelativeSupport`) |
| 18 | `internal_tandem_duplication` (recover) | split-read lists with fragment filters, coverage, exon index | **done** (WP10: `RecoverArribaInternalTandemDuplication`; coverage = `IArribaCoverage`) |
| 19 | `intronic` (`filter_both_intronic.cpp`) | read lists with `exonic` per alignment | **done** (`FilterArribaBothIntronic`; WP15: reads the lists via `ArribaAlignment.IsExonic`; per-event flags for callers without lists) |
| 20 | `known_fusions` (recover) | known-fusion list lines (Arriba's lists for hg19 and hg38 come with the library: `GetBundledArribaKnownFusionLines`), coverage | **done** (WP10: `RecoverArribaKnownFusions`, `ParseArribaBlacklistItem`; real-file lines parse) |
| 21 | `in_vitro` | per-gene read counts (expression quantile), gene lookup, coverage | **done** (WP10: `FilterArribaInVitro`; gene lookup = `ArribaGenesAt` callback) |
| 22 | `spliced` (`recover_both_spliced.cpp`) | read lists, exon index, coverage | **done** (WP10: `RecoverArribaBothSpliced`) |
| 23 | `select_best` | counts, exon flags, coordinates | **done** (`SelectMostSupportedBreakpoints`, run twice as in `main()`) |
| 24 | `marginal_read_through` | gene geometry, coverage numbers | **done** (`FilterArribaMarginalReadThrough`, WP17; `IsMarginalReadThrough` for one event) |
| 25 | `many_spliced` | counts, spliced flags, geometry | **done** (`RecoverManySpliced`) |
| 26 | `no_genomic_support`, `genomic_support`, `assign_confidence` (`filter_genomic_support.cpp`) | WGS breakpoint list (caller, four-column or VCF lines), coverage | **done** (WP12: `ParseArribaGenomicBreakpoints`, `MarkArribaGenomicSupport`, `AssignArribaConfidence`, `FilterArribaNoGenomicSupport`, `RecoverArribaGenomicSupport`) |
| 27 | `blacklist` (`filter_blacklisted_ranges.cpp`) | blacklist lines (caller; 47-159 MB files are not embedded), gene-name lookup, e-value, insert size | **done** (WP10: `FilterArribaBlacklistedRanges`, `MatchesArribaBlacklistItem`; data supplied as text lines) |
| 28 | `short_anchor` | anchor starts, spliced flags | **done** (`FilterArribaShortAnchor`) |
| 29 | `end_to_end` | geometry, strands, counts, per-gene intronic fraction | **done** (`FilterArribaEndToEnd`, intronic fraction from the `ArribaExonIndex`, WP17, or from a callback) |
| 30 | `no_coverage` | coverage around breakpoints (`coverage_t`), exon index | **done** (WP10: `FilterArribaNoCoverage`; `ArribaCoverage` is a port of `coverage_t` incl. `add_fragment`) |
| 31 | `homologs` | gene sequences | **done** (`IsArribaHomolog`, `FilterArribaHomologs`, opt-in stage of `DetectFusions`) |
| 32 | `mismappers` (`filter_mismappers.cpp`) | read sequences, contig sequences, k-mer index, exon index | **done** (WP12: `ArribaKmerIndex`, `FilterArribaMismappers`) |
| 33 | `isoforms` (recover) | counts, spliced flags | **done** (`RecoverIsoforms`) |

**Record-level filters (A1-34, WP9).** New API in `OncologyAnalyzer.ArribaReadFilters.cs`: `ArribaFragment` (= `mates_t` with its name: 2 alignments for discordant mates, 3 for a split read: MATE1, SPLIT_READ, SUPPLEMENTARY; multimapper and duplicate flags;
`Filter` set by the filters), `ArribaAlignment` (contig, start, end, strand, `ArribaCigarElement` list with BAM operation codes, read sequence, gene set; `PreClipping`/`PostClipping` as in `alignment_t`; `ToAlignedRead()` feeds `IsLowEntropyFragment`),
`ArribaExon` + `ArribaExonIndex` (`make_annotation_index` and `is_breakpoint_spliced` ported, so the splice-site tests of `homopolymer` and `multimappers` run on the real index structure, not a callback). Every filter takes the fragments in the iteration order of Arriba's
`chimeric_alignments_t` (ordered map: sort by ordinal read name), skips fragments already discarded, sets the filter and returns the remaining count. The gene sets of the alignments come from `AnnotateArribaFragments` (WP17); the inputs that stay caller-supplied are
the contig sequences (`mismatches`, `multimappers`) and the interesting/viral contig masks. Deviations: (1) `filter_mismatches` evaluates `1 - (1 - g/4^(L-m))^C(L,m) > 0.01` in the 80-bit `long double` of x86. With more than 32 matching bases (`4^(L-m) > 2^64`) the base is rounded to a multiple of 2^-64, and
from `g/4^(L-m) <= 2^-65` on it is exactly 1, so that the read is kept however large `C(L,m)` is (also when it overflows to infinity). `FilterArribaMismatches` rounds `g/4^(L-m)` to the same multiple and computes the power with `StatisticsHelper.ExpM1`/`Log1P` in double. The smallest genome that
discards an alignment was compared for all lengths up to 320 and all numbers of mismatches (51 680 pairs). With the default P-value cut-off all are equal except two (L = 32 and 33 with one mismatch), with the cut-off 0, where only this term counts, except three; these differ by one base at genomes above 7.7e12 bases. The form without the rounding differed for 11 143 and 22 583 pairs. In a genome of 3.1e9 bases and with the default cut-off it discarded reads that the original keeps when they have 129 mismatches or more: the product in `calculate_binomial_coefficient` is then infinite, and an infinite or undefined probability is below no cut-off (F139; in the other direction, a stored whole run of Arriba with a genome of 22 kb, case 6000238, discards a read that the unrounded form keeps); (2) the C++ reads `std::string::operator[]` at `size()` as NUL, which is reproduced; reads beyond are undefined behaviour in C++ and raise `ArgumentException` here.
**Coverage and recover stages (A1-35 / A1-36, WP10).** `OncologyAnalyzer.ArribaCoverage.cs`, `ArribaBlacklist.cs`, `ArribaRecover.cs`. Coverage is an interface, `IArribaCoverage`, with the three queries of Arriba's `coverage_t`
(`fragment_starts_here`, `fragment_ends_here`, `get_coverage`; 20-bp windows, upstream = window - 1, downstream = window + 1, -1 for a contig without coverage), implemented by `ArribaCoverage` (a port of `coverage_t` including `resize` and `add_fragment`
from BAM-like records) or by any caller callback. Reproduced quirk: `add_fragment` compares `bam_cigar_type(op)` (soft clip -> 1) with `BAM_CSOFT_CLIP` (4), which is never true, so only improper pairs mark a fragment chimeric. Blacklist and known-fusion lists are
passed as text lines (format of `database/blacklist_*` / `known_fusions_*`); `parse_blacklist_item` (strand prefix, `chr` stripping, `M` -> `MT`, asterisk contig prefix via the ordered contig map, strtol rules) and `matches_blacklist_item` are ports, bins of 100 kb as in the C++.
`ArribaExonIndex.GetExons` ports `get_annotation_by_coordinate` including the `make_union = true` default of `combine_annotations` (a range query returns the union of the exons at its two ends when their intersection is empty; found by the oracle: the first
version used the intersection only and missed ITDs whose second breakpoint lies in an intron). Deviations: C++ dereferences `end()` for an asterisk contig prefix beyond the last contig and for out-of-range window indices (undefined behaviour; treated as 'not found' / exception);
event filters whose result depends on the `fusions_t` iteration order (ITD recovery with fragments shared between events) take the events in that order.

**Genomic support and confidence (A1-35, WP12).** `OncologyAnalyzer.ArribaGenomicSupport.cs`. `ParseArribaGenomicBreakpoints` reads the lines of Arriba's `-d` file; the format is detected per line: first the four columns `contig:position`, `contig:position`, direction, direction
(`upstream`/`-`, `downstream`/`+`), then VCF with `SVTYPE` = `BND`, `DEL` (downstream/upstream), `DUP` (upstream/downstream) or `INV` (both downstream **and** both upstream). `MarkArribaGenomicSupport` (`-D`, default 100 000; `-l`, default 100) stores the closest structural variant with the same contigs
and directions: on each side the genomic breakpoint lies between 5 bases on the wrong side of the transcriptomic one and `-D` bases beyond the end of the gene (beyond the breakpoint for intergenic dummy genes); on one contig, deletions need both genomic breakpoints between the transcriptomic ones, inversions one, internal
tandem duplications distances below `-l`. "Closest" is the smallest sum of the two distances, strict `<`, so the first one wins ties. `AssignArribaConfidence` sets low / medium / high; `FilterArribaNoGenomicSupport` drops low-confidence events without a variant (viral contigs excepted); `RecoverArribaGenomicSupport` undoes
end_to_end, intronic, mismappers, no_coverage, in_vitro and relative_support. Order in `main()`: mark after `find_fusions`; confidence + `no_genomic_support` before `blacklist`; recovery after `mismappers`, then `select_best` and `isoforms`, then the confidence again.

Behaviour of the reference that looks unintended, reproduced and locked by the executed oracle:

| Where | Behaviour | Effect |
|---|---|---|
| `mark_genomic_support`, direction 1 downstream | The search loop steps to lower coordinates for both directions, so only the genomic position nearest to breakpoint 1 is examined | A matching variant is missed when an unrelated one with the same contigs and directions lies closer to breakpoint 1 |
| `mark_genomic_support`, direction 1 upstream | `lower_bound(breakpoint1 + 5)` followed by a step back | The tolerance is 4 bases there, 5 everywhere else |
| VCF records | Only `FILTER` = `PASS` is used; `.` is dropped without a warning (the documentation does not say so) | A call set without filtering information gives no support at all |
| `breakpoint_overlaps_both_genes` in `assign_confidence` | Coordinates are compared without the contig | A translocation between genes whose coordinates overlap by chance is scored like an intragenic event |
| Search for further spliced breakpoints in `assign_confidence` | Discarded events count too | Confidence can rise because of an event that another filter removed |
| `extend_split_read` in `mismappers` | `floor(0.7 * n)` matching bases are required | A clipped segment of one base, or one at the very start of a contig, always counts as mis-mapped |
| `filter_mismappers` | `mismappers >= floor(m * reads)` with at least one (the documentation says "80% or more") | With `-m 0.8`, 1 of 2, 2 of 3 and 3 of 4 mis-mapped reads discard the event |

**Mismappers (A1-35, WP12).** `OncologyAnalyzer.ArribaMismappers.cs`. `ArribaKmerIndex` is `make_kmer_index` (k = 8; genes of the events that are not discarded and not within one gene, flank `max_mate_gap + 2 * mean read length`, positions starting with `N` skipped); Arriba builds it once, before `homologs`.
`FilterArribaMismappers` (`-m`, default 0.8) re-aligns every chimeric read: a split read is mis-mapped when its clipped segment matches the reference next to the alignment, when that segment aligns to the gene of the split read, or when the mate aligns to the gene of the supplementary alignment; a discordant pair when one mate
aligns to the gene of the other. The aligner scores +1 per matching base, -1 per mismatch or skipped base (leading ones are free), seeds on 8-mers, may jump once at a mismatch (reads of 30 bases or more) and at every exon end that is a splice-site, and must reach `int(0.8 * length + 0.5)` (lowered by the clipped fraction for discordant mates);
sequences of 300 bases or more are not aligned. Mis-mapped fragments get the filter and are subtracted from the supporting reads. A fragment shared by several events is judged for the first one only, so the events go in `fusions_t` order.

Not reproduced (undefined behaviour in C++): a reverse split read that ends on the last base of its contig makes the C++ read beyond an empty reference string; here those bases count as mismatches.

**From alignments to events (A2-1, A2-7, WP17).** `OncologyAnalyzer.ArribaAnnotation.cs`, `ArribaFindFusions.cs`. One GTF or GFF3 file (`BuildFusionGeneAnnotation`) serves the stages and the transcripts of an event (`ArribaGene.Source`). Order of `main()`:

| Step | Function | Arriba |
|---|---|---|
| 1 | `BuildArribaGeneAnnotation(models, contigNames, assembly)` | `read_annotation_gtf`: 0-based coordinates, contig ids in the order of the assembly (others are added), exon links, genes beyond the end of a contig left out; exonic lengths |
| 2 | `MarkArribaMultimappers` | `mark_multimappers`: names that differ only in `,HI` |
| 3 | `DetectArribaStrandedness`, `AssignArribaStrands` | `detect_strandedness` (first 100 suitable split reads, 95 %), `assign_strands_from_strandedness` |
| 4 | `AnnotateArribaFragments` | `annotate_alignments`: genes of the exons at both ends of an alignment, narrowed by the splice sites of its introns and clips; genes without exon; dummy genes for intergenic alignments (at most 10 kb apart, not across a known gene). Sets `Genes`, `IsExonic`, `PredictedStrandForward` and returns the annotation with the dummy genes |
| 5 | duplicate and contig filters, `EstimateArribaFragmentLength` | `estimate_fragment_length`: at least 10 000 split reads, outliers beyond three standard deviations removed; `MaxMateGap` = mean + 3 standard deviations. `null`: use `DefaultArribaFragmentLength` (200) for the mate gap and the read length |
| 6 | `FilterArribaReadThrough` ... `FilterArribaLowEntropy` | the read-level filters. `low_entropy` also examines split reads that look like a tandem duplication when another filter than `duplicates` has discarded them |
| 7 | `FindArribaFusions(fragments, exonIndex, maxMateGap, subsamplingThreshold)` | `find_fusions`, `predict_fusion_strands`, `predict_transcript_start` |

Two results of Arriba depend on its build, not on its input. (1) Genes and exons of a region are ordered by memory address. The order decides which gene an alignment with several genes names first, the preferred exon in a tie of `get_spliced_distance`, and how often `exonic_length` counts a region
when the exons of overlapping genes alternate in the file. The library uses the order of the annotation file, which is the order of ascending addresses. (2) Events are visited in the order of an `unordered_map`; the library reproduces the C++ library of GCC (`Seqeron.Genomics.Infrastructure.LibstdcxxUnorderedKeys`), i.e. a build with g++ on Linux.

Behaviour of the reference that looks unintended, reproduced and locked by the executed oracle:

| Where | Behaviour | Effect |
|---|---|---|
| `estimate_fragment_length` | The test for a normal distribution counts gaps `> mean - sd` **or** `< mean + sd`, which is every gap | Outliers are removed until none is left; the distribution is never found to be skewed |
| `annotate_alignments` in `main()` | For an alignment over several dummy genes the start is tested on the forward strand for every kind of alignment, and the gene of mate 1 is the fall-back | The mate of a pair can get a dummy gene that does not contain its breakpoint |
| `get_boundaries_of_biggest_gene` | Lowest start and highest end of all genes, not the bounds of the biggest one | `read_through` looks at a larger region where genes overlap |
| `calculate_intronic_fraction` | The bases behind the last exon do not count, and a gene without exons has the fraction 0 | A dummy gene counts as fully exonic |
| `filter_marginal_read_through` | Read-through events between two intergenic regions are skipped before they are counted | The printed number of remaining events is too low; so is the returned one |
| `filter_marginal_read_through` | The positions in the donor and in the acceptor are set in one `else if` chain, so only one of them is computed; the other keeps its start value 1, which counts as marginal | One breakpoint within the outer 1 % of its gene is enough. The comment in the source asks for both |

Check: 9 000 random cases (GTF files with overlapping genes on both strands, several isoforms, genes with one identifier on two strands, coordinate-sorted and gene-sorted files; split reads, pairs and single-end fragments on known, viral and intergenic regions), all steps in the order of `main()`, from the GTF file and the alignments only:
34 074 134 compared values (genes, exons, genes and strands of the alignments, filters, fragment length, every field and list of the events in their order), no difference. 52 of the cases are stored in `arriba_find_fusions_oracle.txt.gz`. The iteration order was also compared with a C++ program for up to 100 000 elements.

**From SAM records to the list of events (A2-1, WP18).** `OncologyAnalyzer.ArribaChimericReads.cs`, `ArribaPipeline.cs`. `ReadArribaChimericAlignments` is `read_chimeric_alignments`: it goes once over the records of `SequenceIO.ReadSam` and collects

| Kind of read | Rule | Fragment |
|---|---|---|
| Split read | A supplementary alignment, and a primary alignment with an `SA` tag that is clipped at the outer end of the fragment (paired reads) | Both mates and the supplementary alignment |
| Discordant mates | Paired, not a proper pair | Both mates |
| Read-through | A proper pair or single read whose ends lie in different genes: an intron that contains the end of the first or the start of the second gene, or the mates on both sides of the space between them | The read is cut at the intron and becomes a split read; without an intron the mates are discordant |
| Tandem duplication | At least 12 clipped bases that align at most `-l` bases away on the same contig (9 to `-l` bases, one mismatch behind the first six bases, at least 15 matches or the whole clip), but do not continue the alignment | A split read, name + `ITD` |

Secondary alignments (`,HI` in the name) are further alignments of the same read. A fragment whose alignments do not fit together is left out and counted (`MalformedCount`); overlapping segments of a split read are shortened; a single-end split read becomes a paired-end one whose mate is a copy of the longer segment.
Of all records it counts mapped reads on interesting contigs, the reads of every viral contig that align without clips, indels and short repeats, and the coverage. With STAR's separate `Chimeric.out.sam` (`-c`) this file gives the split reads and discordant mates, the main file the rest.

`RunArriba` then runs the stages of the table above in the order of `main()` with the options of `options.cpp` (`ArribaOptions`, same defaults and ranges). A filter in `DisabledFilters` (`-f`) does not run; `blacklist`, `known_fusions` and the stages with structural variants run when their lines are given. The result (`ArribaRun`) holds all events in the order
of `fusions_t` with the filter that discarded them, `Remaining` and `Discarded`, the number that Arriba prints for every stage, the fragments, the coverage and the annotation with the dummy genes. Three rules concern the state between the stages: without an estimated fragment length `-F` (200) stands for the mate gap and for the read length; the flank of the k-mer index is
`max_mate_gap + 2 * read length`; of several genes with one name, the last one of the file is found by its name (blacklist, known fusions).

| Behaviour of the reference that looks unintended | Here |
|---|---|
| Single-end reads with a separate `Chimeric.out.sam`: its fragments are checked again after the main file, in the form that the first check gave them, and all are discarded as malformed | Reproduced (`MalformedCount`, `FragmentsPerFile`); single-end data need `--chimOutType WithinBAM` |
| `coverage_t::add_fragment` compares `bam_cigar_type` with `BAM_CSOFT_CLIP`, which is never equal | Reproduced: clipped reads that are not chimeric count as starts and ends of fragments |
| `is_interesting_contig` looks for the first occurrence of a segment: `*ab` does not match `abab` | Reproduced |
| `breakpoint_overlaps_both_genes` compares coordinates without the contigs, so a breakpoint on `chr1` can lie "in" a gene of `chr2` (stages `intragenic_exonic`, `min_support`, `end_to_end`, `spliced`, `many_spliced`, confidence) | Reproduced |
| Reads with `=` in the CIGAR string do not count as viral reads (`X` does) | Reproduced |
| `make_annotation_index` makes one entry per gene, not per contig: with fewer genes than contigs it writes outside of the index | No such limit |
| An unmapped record in `Chimeric.out.sam` gets the contig id of a table entry that does not exist | Ignored |
| A chimeric primary alignment without sequence (`*`) reads bases behind the record | `ArgumentException` |
| No mapped reads, no chimeric reads, no sequence for an interesting contig: the program stops with a message | `ArgumentException` |
| The program refuses to run without a blacklist unless `-f blacklist` is given | The stage is left out |
| A record on a contig that the header lacks counts as unmapped (htslib) | The same for records that the caller makes; `SequenceIO.ReadSam` refuses such a file |

Check: 6 001 cases (0-5999 with random genomes, annotation, reads and command lines, and the example of section 7.1), run by the whole unmodified program on files and by `RunArriba` on the same lines: 33 204 303 compared values (after reading: counts, coverage and all alignments; at the end: the number of every stage, the filter of
every fragment, all fields and read lists of the events in their order), no difference. 30 of the cases are stored in `arriba_pipeline_oracle.txt.gz`.

**The output files (A2-8, WP19).** `OncologyAnalyzer.ArribaOutput.cs`, `ArribaFusionTranscript.cs`. `WriteArribaOutput(writer, run)` writes `fusions.tsv`, with `discarded: true` it writes `fusions.discarded.tsv`; `GetArribaOutputRows` returns the same lines as typed rows (`ArribaOutputRow`, `ToString()` is the line).
Four settings of `ArribaOptions` belong to the output only: `Tags` (`-t`), `ProteinDomains` (`-p`), `PrintExtraInfoForDiscardedFusions` (`-X`) and `FillSequenceGaps` (`-I`). Without `-X` the discarded events have no transcript, peptide, reading frame, transcript ids and read names.

| Column | Rule |
|---|---|
| Order of the lines | Confidence, number of supporting reads (both descending), e-value (ascending), gene ids, breakpoints; the events between the same two genes stand together at the place of the best of them. Discarded events keep the order of `run.Discarded` |
| `gene1`, `gene2` | Gene 1 is the 5' gene, or the one with the lower coordinate when the transcript start is not known. Intergenic breakpoint: the closest genes before and behind it with their distances, `A(120),B(3400)` |
| `site1`, `site2` | `intergenic` outside of the gene; `intron` when no exon of the gene has the breakpoint; `CDS` when some isoform is coding there; else `5'UTR` or `3'UTR` by the majority of the isoforms, `UTR` on a tie, `exon` without a coding region. `/splice-site` is added to all but the first two |
| `type` | From contigs, directions and strands (`GetArribaFusionType`) |
| `fusion_transcript` | See below |
| `transcript_id1`, `transcript_id2` | The isoforms that fit the assembled transcript best (as in `ResolveFusionTranscripts` with the predicted strands, ONCO-FUSION-003). If several fit equally well, the first pair that is in frame; without an isoform of the 3' part only the first one of the 5' part is tried |
| `reading_frame`, `peptide_sequence` | Translation of the assembled transcript between the gaps next to the junction, from the start codon of the 5' isoform or in its frame; needs `ATG` at the start of the coding region. The peptide is left out when the frame is `stop-codon` |
| `retained_protein_domains` | Domains of gene 1, a pipe, domains of gene 2 with their retained fractions (`GetRetainedProteinDomains(domains, event)`); nothing for a gene that is transcribed in antisense direction or in unknown direction |
| `tags` | Labels of the lines of `Tags` whose first gene or range matches gene 1 and whose second one matches gene 2 (rules of the blacklist, without its keywords); characters outside of `!`-`~` and commas become `_` |
| `filters` | Filter of the event, and the filters of its reads with the number of reads, in alphabetical order |

The transcript is assembled from the reads. For each breakpoint the aligned bases of the split reads, of their mates and of the discordant mates (these only within 200 bases of the breakpoint) are piled up. The most frequent allele of a position is taken; `?` when less than 75 % of the reads have it and it is not the reference base. Positions far from the breakpoint
with less than 10 % of the highest coverage are cut off. The signs: `|` junction; two pipes around bases that belong to neither gene; lower case: differs from the reference; `[..]` insertion; `-` deletion; `___` intron; `...` not covered. With `FillSequenceGaps` the transcript is completed with the exons of the selected isoforms: `(..)` added bases,
`^` and `$` start and end of the isoform.

| Behaviour of the reference that looks unintended | Here |
|---|---|
| `get_fusion_type` tests "upstream and reverse strand" twice for an inversion at the 5' ends: two genes on the forward strand that are joined at their 5' ends are called `inversion/3'-3'` | Reproduced |
| `fill_gaps_in_fusion_transcript_sequence` does not extend an imprecise 3' breakpoint in the last exon; the first exon, which has no splice site at its start, is extended | Reproduced |
| `is_in_frame` for a peptide without junction (3' part of one or two bases) reads behind the end of the string: `in-frame` whenever a residue of the wild-type protein occurs | Reproduced in the table; `ClassifyFusionPeptide` returns `Unknown` |
| `N` in the reference within a gap that `-I` fills is skipped in the translation, which shifts the frame; a `?` from the reads counts as a base | Reproduced |
| `get_transcripts` visits the isoforms in the order of their addresses; when coding and UTR rules contradict each other, the result depends on it | Order of the annotation |
| A primary alignment with hard-clipped bases whose event is written: the program ends with `std::out_of_range` | `ArgumentException` |
| Events that differ in their directions only are equal for the sort; `std::sort` leaves their order open when there are more than 16 events | Order of the events |

Check: 1 800 generated inputs (cases 0-599, 2000000-2000399, 2001000-2001399 and 2002000-2002399 of `harness18.cpp`; genomes, GTF, SAM, tags, protein domains and random command lines) were run through the original program, with its isoform maps ordered by transcript id, and through this code. 8.1 million values were compared, among them 97 992 lines and
line counts of the two files: all equal. In 18 of the inputs both end with an exception (hard-clipped primary alignment). 49 cases are stored in `arriba_output_oracle.txt.gz`; the lines of the unmodified program are the same there. The table of types was compared for every combination of its inputs (3 072).

**Names in the GTF file (`-G`, A3-10, WP30).** Files of other publishers name attributes and features differently. `ArribaOptions.GtfFeatures` takes the names, `GtfFeatureNames.Parse` reads the text of the option `-G`:

| Name in `-G` | Property | Default | Stands for |
|---|---|---|---|
| `gene_name` | `GeneName` | `gene_name\|gene_id` | attribute with the name of the gene |
| `gene_id` | `GeneId` | `gene_id` | attribute with its identifier |
| `transcript_id` | `TranscriptId` | `transcript_id` | attribute with the identifier of the transcript |
| `feature_exon` | `Exon` | `exon` | records (third column) that are exons |
| `feature_CDS` | `Cds` | `CDS` | records that are coding regions |

The first name of a list that a record has counts. All five names must be given; pairs are separated by commas or white space, alternatives by `|`; a repeated name adds alternatives. Example for RefSeq files that have `gene` in place of `gene_name`: `gene_name=gene|gene_id gene_id=gene_id transcript_id=transcript_id feature_exon=exon feature_CDS=CDS`.
Pass the records of the GTF file to `RunArriba` (the overload with `GffParser.GffRecord`), or the names to `BuildFusionGeneAnnotation` when the gene models are needed elsewhere; an annotation that is built already does not change. Without any record with the names `RunArriba` throws `ArgumentException`, where Arriba stops and proposes `-G`.

**Exons that occur twice or overlap (A3-16, WP30).** Arriba links each exon record with the one before and the one behind it (sorted by end, then start) and follows these links from the first and the last exon of the transcript; the links and the assignment of coding regions use the whole transcript identifier, version included. The library keeps the records with their links
(`FusionTranscript.ExonRecords`) and walks them in the same way, for `fusion_transcript`, `peptide_sequence`, the sites, the choice of the isoform and the fragment length. The domain file is read as text, as in `get_gff3_attribute`: the first `gene_name=`, `gene_id=` and `Name=` count, also at the end of another name (`ref_gene_name=`), and values may be empty. `gene_name ""` is an
empty name for Arriba; the scripts of STAR-Fusion skip it and take the next one, e.g. `ref_gene_name "ALK"`.

Check: 460 generated inputs (cases 5000000-5000059 and 5000100-5000499 of `harness18.cpp`) with repeated, overlapping and touching exons, transcript versions, `-G` and irregular domain files: 1 779 983 values, no difference. Of the 238 inputs without `-G` the library of before had differences in 119. Six of the cases are stored.

**The scripts for the results (A3-8, WP30).** `OncologyAnalyzer.ArribaScripts.cs`.

| Script | Here | Rules |
|---|---|---|
| `convert_fusions_to_vcf.sh` | `WriteArribaVcf(writer, lines, assembly, reference)`, or with a function for the reference base | VCF 4.3, two breakend records per fusion; QUAL 0.5, 2 or 5 for low, medium or high confidence; the non-template bases stand in ALT. For an inversion the bases in the second record are not complemented a second time, as in the original |
| `annotate_exon_numbers.sh` | `AnnotateArribaExonNumbers(lines, records)` | `exon_number` of the exon of the selected isoform that contains the breakpoint, two bases tolerance; the two columns go into the VCF file as `EXON_NUMBER`. The attribute is read from the GTF records, the gene models do not hold it |
| `extract_fusion-supporting_alignments.sh` | `GetArribaSupportingAlignments(row, alignments)` | Alignments of the reads in `read_identifiers` that overlap the million bases on both sides of a breakpoint, sorted, equal records once |
| `quantify_virus_expression.sh` | `QuantifyArribaVirusExpression(alignments, options)`, `WriteArribaVirusExpression` | Per viral contig (`AC_`, `NC_`) the alignments that cover the whole read (`M`, `X`, `N`), form a proper pair and have no tandem repeat; RPKM; a strain that shares more than 10 % of its 12-mers with one of higher expression is left out; at least 100 bases and more than 5 % of the genome covered. Limits below 0 or NaN are refused (row 23 of 5.4) |
| `run_arriba_on_prealigned_bam.sh` | not ported | Realigns the unmapped and clipped reads of an existing BAM file with STAR and starts Arriba on the result; the aligner is an external program. `RunArriba` takes the alignments that this script or STAR has written |
| `draw_fusions.R` | not ported | Plotting only |

`SequenceIO.ReadSam` reads the records once, while they are enumerated: `RunArriba`, `GetArribaSupportingAlignments` and `QuantifyArribaVirusExpression` on the same alignments need `Records.ToList()`; a second enumeration of the records of a reader throws `InvalidOperationException` (F173).

The reader of the script loses a tab at the start of a line, so that all columns of a fusion move when `gene1` is empty; here an empty name stays a column. Differences: rows 20 and 21 of 5.4. Check: 16 stored cases for each of the four kinds (table, viruses, reads, cells; `fusion_scripts_oracle.py`, unmodified scripts), and once 300 cases of each: 2 102 lines with exon numbers, 6 879 lines of VCF and 7 179 with exon numbers, 745 lines of viruses, 769 fusions with 5 790 alignments, 4 987 lines by cell, no difference. Also the tables of 23 whole runs of Arriba (741 lines), no difference; there the two comparisons of positions in `annotate_exon_numbers.sh` were made numeric (row 20).

**Chained stages (A2-2, A2-3, A2-5, A2-11, A2-12, A2-14, WP15).** The stages share one state, as in `main()`: a stage sees the fragments and events as the stages before it left them. Fill `SplitReadList1`, `SplitReadList2` and
`DiscordantMateList` of **all** events and set `ArribaAlignment.IsExonic` (Arriba's `alignment_t::exonic`); nothing else has to be carried from stage to stage. The rules:

| State | Used by | Rule |
|---|---|---|
| Read lists | `merge_adjacent`, `internal_tandem_duplication`, `intronic`, `in_vitro`, `spliced`, `confidence`, `mismappers`, `multimappers` | When internal tandem duplications are merged, the split-read lists (discarded reads included) of the merged events are appended to those of the remaining one; the discordant-mate list is not |
| Number of all reads | `merge_adjacent`, `in_vitro`, `confidence` | Size of the lists; `SplitReadList1Count`, `SplitReadList2Count`, `DiscordantMateListCount` count only for an event whose split-read (or discordant-mate) lists are empty |
| Exonic reads | `intronic` | Reads of the lists that are not discarded at that moment, when their alignments have `IsExonic`; `HasExonicSplitRead` / `HasExonicDiscordantRead` when the lists are empty or no alignment has it; a mixture is an `ArgumentException` |
| Reference bases | `top_expressed_viral_contigs`, `mismatches`, `multimappers`, `homologs`, `mismappers` | Upper and lower case are the same: Arriba converts the FastA file to upper case (`load_assembly`), so soft-masked bases are ordinary bases. Only `N` / `n` is masked |
| Read bases | all stages that read them | `ArribaAlignment.Sequence` holds the letters of a BAM record, where Arriba gets them: lower case becomes upper case, `U` becomes `T`, unknown characters `N` (htslib 1.22.1 `seq_nt16_table`) |

Malformed input is refused with `ArgumentException` (or a subclass): null elements, contigs that a mask, the coverage or the assembly does not have, alignments that reach beyond their read, contig or coverage track. The original has undefined behaviour or terminates there; where it defines a result
(unknown contig in `coverage_t`, contig missing in `multimappers`), that result is returned. `ArribaAlignment.ParseCigar` reads the string with `Seqeron.Genomics.Core.Cigar.Parse`, which refuses what htslib refuses (`FormatException`: operation without length, trailing digits, unknown operation, length of 2^28 or more); `*` (no CIGAR) is refused here, because Arriba looks only at mapped reads.

Check: 700 random cases (56 269 events, 18 494 of them internal tandem duplications, 165 864 fragments), 14 read-level stages, `find_fusions` and 28 event stages of the unmodified C++ in the order of `main()`; the C# stages start from the initial state only. All 8 627 489 compared values (filters, counts,
e-values, confidence, genomic breakpoints after every stage, read lists at the end) agree, with the reference as in the soft-masked FastA file, in upper case and in lower case, and with reads in mixed case. Before the correction 244 971 values differed with an upper-case reference (final filter of 789 events) and
1 360 631 with the soft-masked one (3 812 events). 14 of the cases are stored in `arriba_chain_oracle.txt.gz`. `inconsistently_clipped`, `long_gap`, `low_coverage_viral_contigs`, `marginal_read_through` and `many_spliced` ran but changed nothing in these cases; their own oracles cover them.

**Homologs (A1-9).** `IsArribaHomolog` ports `is_homolog`: same gene or overlapping genes are never homologs; the smaller gene (`end - start`) is reverse-complemented when the strands differ
(Arriba's `dna_to_complement`, which leaves IUPAC codes unchanged and swaps `[`/`]`); non-overlapping 8-mers (step 8, while `pos + 16 < size`) are looked up in the 8-mer index of the bigger gene
(`T=0,G=1,C=2`, everything else 3; positions whose first base is `N` are not indexed) and counted when the following 8 bases are identical too; the gene is a homolog when
`matching * 8 >= length * max_identity_fraction` (single precision; early abort when the remaining bases cannot reach it). The sequences come either as in Arriba from the assembly and one `ArribaKmerIndex` for the
whole run, the same object that `FilterArribaMismappers` takes, or as strings (`Func<ArribaGene,string>`: gene bases from the start coordinate plus a flank of at least 17 bases, standing for the padding of the index); both forms use
the same index code and give the same result. Stage 2 compares each event with the later ones of the reversed list
(`push_front`), finds the shared gene, tests the two other genes for homology and drops the event with fewer anchor classes (split reads in gene1 / gene2 / discordant mates), fewer supporting reads, or
higher e-value. In `DetectFusions` the stage is opt-in (`FusionFilterOptions.ArribaGeneSequence`; geometry with gene names required) because it needs sequences.

**Blacklist / known fusions / protein domains data (A1-33, one-time check, 2026-12-23).** `git ls-tree -r origin/master` of `suhrig/arriba` (tip `02bfd7d`, "Arriba 2.5.1", 130 files) contains **no** `database/` directory,
no blacklist, known-fusion or domain file (only `source/*blacklisted_ranges*`, `source/*known_fusions*`, `source/*protein_domains*` code, `test/fusions.tsv`); the repository README states "the git repository does not include the blacklist
and other database files" and `documentation/04-Input-files.md` says they are in the release tarballs (`database/blacklist_*`). The GitHub REST API (`api.github.com`) answers 403 in this environment. The **release tarball is reachable**:
`https://github.com/suhrig/arriba/releases/download/v2.5.1/arriba_v2.5.1.tar.gz` (488 221 878 bytes, md5 `2368f5e611aee356cb1a9437411f8941`) contains `database/blacklist_{hg19_hs37d5_GRCh37,hg38_GRCh38,mm10_GRCm38,mm39_GRCm39}_v2.5.1.tsv.gz`
(46.6 / 54.8 / 159 / 103 MB), `known_fusions_*_v2.5.1.tsv.gz` (hg38: 12 KB, 1 166 lines, Mitelman Database), `protein_domains_*_v2.5.1.gff3` (hg38: 21.6 MB, Pfam), `cytobands_*`, the viral RefSeq FASTA and a prebuilt `arriba` binary; the
LICENSE states MIT for "code & executable, documentation, and database files", `database/CREDITS` names the underlying data sources (Mitelman, Pfam, HPA/ENCODE/Roadmap/BodyMap/NCT MASTER, UCSC). Consequences: the blacklist
data are not embedded (47-159 MB); the filter takes them as lines from the caller (`FilterArribaBlacklistedRanges`, WP10); the earlier
"BLOCKED: Arriba domain GFF only in release tarball" (A1-31) and "unreachable" (A1-32) premises are obsolete: the files are reachable through the proxy, and the known-fusion lists (12 KB) are embedded (`GetBundledArribaKnownFusionLines`, F57).

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | The input of `DetectFusions` is per-candidate counts | Interface | None with `PredictStarFusionCandidates`; candidates of another caller carry its counting rules | accepted | |
| 2 | A stop codon that arises at the junction or in retained non-coding bases needs the peptide | Input | Without `FusionPeptide`, StopCodon is reported for a 5' breakpoint in the 3'UTR and for `FivePrimeStopCodonRetained` | accepted | Arriba `is_in_frame` ported |
| 3 | Spanning-only candidates dropped at default min_junction_reads=1 | Fidelity | Matches STAR-Fusion.filter (earlier version accepted S>=5) | fixed (F15) | |
| 4 | Arriba event filters take events in the iteration order of `fusions_t` | Assumption | `unordered_map` order is libstdc++-specific; ties of `select_best`, `homologs` stage 2, `recover_isoforms` follow it | accepted | Oracle prints the order it executed |
| 5 | Homolog test with gene strings: the index covers the gene and the flank given by the caller (the overload with `ArribaKmerIndex` has no such restriction) | Assumption | Equal to Arriba whenever the padding (insert size + 2 reads) exceeds 8 bases and the gene is not within 17 bases of the contig end | accepted | Verified on 1 952 gene pairs, with strings and with the shared index |
| 6 | `fusion_partners[...]` default insertion while iterating (C++ UB when the partner is not yet a key) not reproduced; absent partner counts as 0 | Fidelity | only for events sharing identical `(gene, bp1, bp2)` with different partners | accepted | |
| 7 | Confidence uses the sizes of the read lists (duplicates and discarded reads included) | Input | A caller without fragment lists must set `SplitReadList1Count`, `SplitReadList2Count`, `DiscordantMateListCount`; otherwise the supporting fraction of the coverage is 0 and the confidence at most medium (unless a structural variant supports the event) | accepted | As in Arriba |
| 8 | `ReadStarChimericJunctions` also reads lines with 20 columns and the older format with 14 or 15 | Extension | STAR-Fusion reads 21 columns only and drops other lines without a message. The missing columns are the read group (absent = `GRPundef`) and scores that no script uses | accepted | STAR omits the last column without `--outSAMattrRGline`; other column counts are skipped and counted (`SkippedLines`) |
| 9 | A breakpoint whose 15 exonic or 2 intronic bases begin before the first base of a contig | Input | Empty dinucleotide and entropy 0; the original stops with an error (`samtools`: "Coordinates must be > 0") | accepted | Beginning at position 0 the original itself writes these values |
| 10 | Several genes with one symbol: the gene span of the symbol is that of the last gene of the annotation | Determinism | The original takes the last line of `ref_annot.gtf.gene_spans`, whose order is the random order of a Perl hash | accepted | The same holds for `AnnotateFusion`, and for `PredictStarFusionCodingEffects` when the call has no gene identifier |
| 11 | STAR-Fusion: gene models follow `BuildFusionGeneAnnotation` (Arriba's rules) | Input | Genes and transcripts above 3 Mb and six erroneous GENCODE transcripts are left out; the original uses every exon line. A gene with exon lines on `chr9` and on `9` is one gene with the first of the two names, also in `AnnotateFusion` | accepted | One annotation object serves both paths |
| 12 | Rows with the same score and breakpoints are ordered by gene | Determinism | The original leaves them in the random order of a Perl hash | accepted | |
| 13 | Several transcripts above 3 Mb with exons in one gene are removed in the order of the file | Determinism | Arriba takes them in the order of a C++ hash table. Only the bounds of a gene that shares such a transcript with another gene can differ, because each removal adapts the gene of the last exon record only | accepted | The named GENCODE transcripts have a fixed order |
| 15 | `PredictStarFusionCodingEffects`: a breakpoint without strand has the strand of its gene | Fidelity | `fusion_to_coding_region_effect.pl` takes it for `-`. For two genes on the forward strand it then joins the parts that the fusion loses: `1-15` with `1-15`, both complete coding sequences, for a junction behind base 6 (executed) | accepted | Fusions with spanning fragments only; every other breakpoint has a strand |
| 16 | Coding effects that are equally good come in the order of the annotation, read names in ordinal order | Determinism | The original takes them in the random order of a Perl hash, so its best effect can change from run to run | accepted | |
| 17 | Pfam domains are compared with the breakpoint in bases although their positions count amino acids | Fidelity | As the original (default): domains behind the breakpoint appear in `PFAM_LEFT`, domains of the retained right part are missing in `PFAM_RIGHT` | accepted | `ConvertDomainPositions: true` compares amino acids |
| 18 | FusionAnnotator: a contig name with a colon | Fidelity | The original splits `contig:start-end:strand` at every colon and reports `LOCAL_INVERSION:1000-2000:2100-3000:[1]` for two neighbours on `HLA:1` (executed); the library uses the contig, coordinates and strand | accepted | |
| 19 | `build_prot_info_db.pl`: an isoform whose reading frame is not found | Fidelity | The original also leaves out the first isoform of the gene, which is a random one; the library leaves out the isoform itself only | accepted | Such isoforms have an early stop codon or a CDS that is no reading frame |
| 20 | `AnnotateArribaExonNumbers` compares positions as numbers and takes the first of several attributes that end with `transcript_id` | Fidelity | `annotate_exon_numbers.sh` compares them as text, so an exon whose bounds have different numbers of digits (99990 to 100100) is not found and the script writes `.` (executed with mawk and gawk). It takes the last of these attributes, Arriba the first, so that with `orig_transcript_id` behind `transcript_id` it finds no exon (executed) | accepted | The other scripts of Arriba compute with numbers |
| 21 | `QuantifyArribaVirusExpression` counts records only | Fidelity | `quantify_virus_expression.sh` also counts every header line but `@SQ` as a mapped read, among them the lines that samtools adds; RPKM differs by the share of these few lines in the total | accepted | `OtherMappedReads` can add them; with it the numbers are those of the script |
| 22 | Cells and read names of `WriteStarFusionOutputByCell` are in ordinal order | Determinism | The original leaves them in the random order of a Perl hash | accepted | |
| 23 | `QuantifyArribaVirusExpression` refuses limits below 0 and NaN | Contract | `quantify_virus_expression.sh` takes any text of its environment variables; it applies `MAX_SHARED_KMERS` only to strains that share a word, so a negative value acts as 0 there | accepted | `ArgumentOutOfRangeException` (F175) |

### 5.6 STAR-Fusion from `Chimeric.out.junction` to candidates (review 2026-09, B23 WP20, A2-6)

`PredictStarFusionCandidates` does the work of three scripts and, for every candidate, of a fourth one that STAR-Fusion runs after the filters:

1. **`map_chimeric_reads_to_genes`.** Column 2 and 5 of the file are the first bases of the intron; the breakpoints are the aligned bases next to them. A segment belongs to every gene with an exon that one of its aligned blocks overlaps, on either strand. Its distance is that from the breakpoint
   to the end of the exon that faces it; of the exons of a gene the nearest counts, and of equally near ones on both strands the first that the search tree of the original returns (`RankInTree` gives this order). The search tree of the original takes half-open intervals, so an overlap by the last base of the block or of the exon does not count, and exons of one or two bases and blocks of one base are left out. All this is kept.
2. **`handle_multimapping_reads`.** Consecutive lines with one read name are the alignments of one read. It is removed (`RemovedReads`, with the text of the original), first rule first, when
   a. at most `MinPctMultimapping` (50) per cent of the alignments have a gene on both sides;
   b. in one alignment a gene of the left and one of the right side have the same symbol, or overlap on the genome by more than half of the shorter one, or an aligned block lies in a region that is similar between the two genes (`SimilarRegions`);
   c. on one side less than half of the pairs of genes are similar (`AreGenesSimilar`) or overlap.
3. **`predict`.** Alignments with the same coordinates and CIGAR strings count once (`RemoveDuplicates`). Every pair of a left and a right gene with the same orientation relative to the read is a candidate; if both are antisense, the sides are swapped. Junction reads are counted per pair of breakpoints; the junction is `ONLY_REF_SPLICE` if one read
   had distance 0 on both sides, and has long double anchor support if some read has 25 aligned bases next to the breakpoint on the left and some read on the right. A spanning fragment supports every breakpoint of its gene pair that it flanks, with 5 bases of tolerance (`SpanningFuzz`). A pair without junction reads becomes one candidate, `NO_JUNCTION_READS_IDENTIFIED`, with
   the breakpoints of its last fragment, without a strand.
4. **`append_breakpoint_junction_info.pl`.** The two intronic bases next to the breakpoint and the Shannon entropy of the 15 exonic ones, both in the direction of the gene; `?` without junction reads. It needs `ReferenceSequence`; without it the RT-artifact filter of `DetectFusions` cannot be applied.

Three details of the original are easy to take for errors of the library: the sign of a negative mate gap in the CIGAR string (`-20p`, overlapping mates) is not read, so the blocks behind it are placed as if the gap were positive; `J` holds the junction reads of both partners (`SplitReads5Prime`; `SplitReads3Prime` is 0); contig names are compared as they are
(`chr1` is not `1`), so an annotation with other names than the genome of STAR gives no candidate, and every read in `RemovedReads` with "only Pct (0.00%) of alignments had paired gene anchors".

Checked against the unmodified scripts (STAR-Fusion b200123) from the junction file to the final table: see the Evidence document. Differences from the original: rows 8 to 12 of 5.4.

### 5.7 STAR-Fusion after the filters: annotations, coding effect, tables (review 2026-09, B23 WP29, A3-6 / A3-7 / A3-9)

**Annotations.** `BuildFusionAnnotationLibrary` takes the gene models (distances), the lines of `fusion_annot_lib.gz` (gene or `GeneA--GeneB`, simple annotation, annotation as JSON, separated by tabs; `.` = none) and those of `blast_pairs.dat.gz`; every part is optional. `AnnotateFusion` writes the column `annots` of FusionAnnotator:

| Tag | Condition |
|---|---|
| text of the library | for gene A, gene B, then the pair; the pair is looked up in this order only |
| `SELFIE` | both partners are the same gene |
| `INTERCHROMOSOMAL[chr9--chr22]` | different contigs |
| `INTRACHROMOSOMAL[chr17:4.73Mb]` | one contig; the distance d between the facing ends of the genes (overlapping genes: the length of the overlap) |
| `NEIGHBORS_OVERLAP:+:-:[d]` | 0 < d ≤ 100 000 and the genes overlap; strands of A and B |
| `LOCAL_INVERSION:+:-:[d]` | 0 < d ≤ 100 000, no overlap, different strands |
| `LOCAL_REARRANGEMENT:+:[d]` | 0 < d ≤ 100 000, no overlap, one strand, A lies downstream of B |
| `NEIGHBORS[d]` | 0 < d ≤ 100 000, no overlap, one strand, A lies upstream of B: also the picture of a read-through |
| `BLASTPAIR:{A\|B\|pID:98.20\|E:0.0}` | the pair is in the table of similar genes and one gene is covered by at least 25 % |

With `FusionFilterOptions.FusionAnnotator` the cascade asks for the annotations at the place where the driver runs FusionAnnotator, so that the annotation filter and the RT-artifact filter read them. The tags with positions do not remove a fusion; the names of the normal-tissue and paralog lists do (2.2). They come from the library file, which the caller downloads.

**Coding effect** (`--examine_coding_effect`). Every isoform with a breakpoint in its CDS (stop codon included) is cut there and joined with every isoform of the partner. The codon positions at the junction decide between `INFRAME` and `FRAMESHIFT`; in-frame results come first, then the longer translation. The frame of a CDS is that of its longest open reading
frame, so incomplete CDS are read in the right frame. `ResolveFusionTranscripts` ([ONCO-FUSION-003](Fusion_Breakpoint_Analysis.md)) answers the same question by Arriba's and AGFusion's rules, which also know breakpoints in introns and UTRs, retained introns and stop codons before the junction; `INFRAME` here does not exclude such a stop codon.

**Tables.** `WriteStarFusionOutput` writes `star-fusion.fusion_predictions.tsv`, with `Abridged` the table without read names, with `CodingEffects` the ten additional columns. Number formats: estimated reads `%.2f`, entropies `%.4f`, FFPM as Perl prints a sum (15 significant digits). `NA`, `?` and `.` stand for missing values as in the original.
The later scripts of STAR-Fusion read the tables with `DelimParser.pm`, which needs one field for every column; tabs and line breaks in a value become spaces as in its writer.

**Single cells** (`util/sc/starF_partition_final_by_sc.pl`, A3-17, WP30). For reads with names of the form `barcode@UMI@read`, `WriteStarFusionOutputByCell` writes one line per cell and fusion: the column `Cell` behind the name of the fusion, counts and names of the reads of this cell, and no `est_J`, `est_S` and `FFPM`. The lines of a cell are sorted by the number of
junction reads; a fusion that has spanning fragments only is left out when the cell has a line with junction reads for the same pair of genes. The UMI is not evaluated: two reads with one UMI count twice, as in the original.
With `abridged: true` the columns `JunctionReads` and `SpanningFrags` are left out, as `util/column_exclusions.pl` does for `star-fusion.fusion_predictions.tsv.samples_deconvolved.abridged.tsv` (A4-6, WP33; the 16 stored cases, no difference).

Differences from the original: rows 15 to 19 and 22 of 5.4.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Spanning-only, 4 discordant, 0 junction, `MinJunctionReads: 0` | Rejected | 4 < MIN_SPANNING_FRAGS_ONLY (5) [3] |
| Spanning-only, 5 discordant, 0 junction, default thresholds | Rejected | 0 < MIN_JUNCTION_READS (1) [3] |
| The same with `MinJunctionReads: 0` | Detected | 5 ≥ 5 [3] |
| Spanning-only, `IGH--CRLF2`, 5 discordant, default thresholds | Detected | junction-reads exception [3] |
| Junction=1, total=1 | Rejected | total < MIN_SUM_FRAGS (2) [3] |
| gene5p == gene3p | Skipped | Not a fusion (INV-01) |
| Empty input | Empty list | trivial |
| Phase fields unset (-1), no sites | ReadingFrame = Unknown | No guessing |
| 2 coding bases before the junction, phase fits | ReadingFrame = OutOfFrame | No complete codon of the 5' partner |
| Junction reads only, `LargeAnchorSupport` not set | Rejected | `--require_LDAS` [3] |

### 6.2 Limitations

`RunArriba` takes everything from the alignments, the annotation and the assembly. Only the functions for one event or fragment (`IsReadThrough`, `IsMarginalReadThrough`, `IsProximalReadThroughFragment`) and `DetectFusions` need
geometry, fragment coordinates or predicates from the caller; for `DetectFusions` `PredictStarFusionCandidates` supplies them from the junction file. Not included are the aligner (STAR) and with it `run_arriba_on_prealigned_bam.sh`, and the figures. Reciprocal fusions are treated as distinct
candidates (different 5'/3' assignment).

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

**API usage example:**

```csharp
var candidates = new[]
{
    new OncologyAnalyzer.FusionCandidate("EML4", "ALK", 3, 2, 4, 300, 0), // junction=5, total=9, in-frame
    new OncologyAnalyzer.FusionCandidate("CD74", "ROS1", 0, 0, 5),         // spanning-only: dropped at the defaults
    new OncologyAnalyzer.FusionCandidate("NCOA4", "RET", 0, 0, 4),         // spanning-only, 4 < 5: always dropped
};

IReadOnlyList<OncologyAnalyzer.FusionCall> calls = OncologyAnalyzer.DetectFusions(candidates);
// one call: EML4::ALK, TotalSupport 9, Score 24 (4*5 + 4), ReadingFrame InFrame (300 - 0 is a multiple of 3)

calls = OncologyAnalyzer.DetectFusions(candidates, new OncologyAnalyzer.FusionDetectionThresholds(MinJunctionReads: 0));
// two calls: EML4::ALK, then CD74::ROS1 (J = 0, S = 5 reaches the floor of 5 spanning fragments), ReadingFrame Unknown
```

**From STAR's junction file to calls.**

```csharp
OncologyAnalyzer.StarChimericJunctionFile file = OncologyAnalyzer.ReadStarChimericJunctions(File.ReadLines("Chimeric.out.junction"));
OncologyAnalyzer.FusionGeneAnnotation genes = OncologyAnalyzer.BuildFusionGeneAnnotation(GffParser.ParseFile("ref_annot.gtf"));
IReadOnlyDictionary<string, OncologyAnalyzer.GeneSpan> spans = OncologyAnalyzer.GetFusionGeneSpans(genes);
using FileStream genome = File.OpenRead("ref_genome.fa");
var fasta = new IndexedFasta(genome, IndexedFasta.ReadFai(File.ReadAllText("ref_genome.fa.fai")));
OncologyAnalyzer.StarFusionPrediction prediction = OncologyAnalyzer.PredictStarFusionCandidates(file.Junctions, genes,
    new OncologyAnalyzer.StarFusionPredictOptions(ReferenceSequence: (contig, start, end) => fasta.Fetch(contig, start, end)));
IReadOnlyList<OncologyAnalyzer.FusionCall> calls = OncologyAnalyzer.DetectFusions(prediction.Candidates, options: new OncologyAnalyzer.FusionFilterOptions(
    TotalRnaSeqFragments: file.TotalFragments ?? 0, GeneSpanLookup: gene => spans[gene]));
```

With the files of the CTAT genome library, STAR-Fusion's annotations and its table with the coding effect (`bases` is the callback above):

```csharp
OncologyAnalyzer.FusionAnnotationLibrary library = OncologyAnalyzer.BuildFusionAnnotationLibrary(genes, fusionAnnotLibLines, blastPairsLines);
calls = OncologyAnalyzer.DetectFusions(prediction.Candidates, options: new OncologyAnalyzer.FusionFilterOptions(
    TotalRnaSeqFragments: file.TotalFragments ?? 0, GeneSpanLookup: gene => spans[gene], ArePartnersParalogs: library.AreGenesSimilar,
    FusionAnnotator: name => OncologyAnalyzer.AnnotateFusion(name, library)));
OncologyAnalyzer.WriteStarFusionOutput(writer, calls, new OncologyAnalyzer.StarFusionOutputOptions(Abridged: true,
    CodingEffects: call => OncologyAnalyzer.PredictStarFusionCodingEffects(call, genes, bases).Take(1)));
```

The example line of the STAR manual, `chr22 23632601 + chr9 133729450 + 1 0 0 SINATRA-0006:3:3:6387:56650 23632554 47M29S 133729451 47S29M40p76M`, gives with exon 14 of *BCR* (`chr22:23632526-23632600`, hg19) and exon 2 of *ABL1* (`chr9:133729451-133729624`) the candidate BCR--ABL1 with one junction read, breakpoints `chr22:23632600:+`
and `chr9:133729451:+`, a reference splice and long double anchor support (47 and 29 bases). The original scripts write the same row; the test is `PredictStarFusionCandidates_ExampleOfTheStarManual_IsBcrAbl1`.

**From SAM records to a fusion.** Two genes with three exons of 200 bases each on the plus strand: A on `chr1` (exons at 501, 1001 and 1501) and B on `chr2` (1801, 2201 and 2601); exon 2 of A is joined to exon 2 of B. Paired reads of 50 bases, 62 fragments:

| Fragments | Records | Seen by Arriba as |
|---|---|---|
| 12 (`s15`-`s26`) | The first mate has a = 15 ... 26 bases of A: `aS(50-a)M` at `chr2:2201` with an `SA` tag and the supplementary alignment `aM(50-a)H` that ends at `chr1:1200`; the second mate lies in B | Split read of B (`SplitReads2`) |
| 8 (`t20`-`t27`) | The second mate has a = 20 ... 27 bases of A: `aM(50-a)S` that ends at `chr1:1200`, supplementary alignment at `chr2:2201`; the first mate lies in A | Split read of A (`SplitReads1`) |
| 2 (`d1`, `d9`) | One mate in exon 2 of A, the other in exon 2 of B, not a proper pair | Discordant mates |
| 40 (`n...`) | Proper pairs within exon 2 of A or B | Mapped reads and coverage |

```csharp
FusionGeneAnnotation genes = OncologyAnalyzer.BuildFusionGeneAnnotation(GffParser.Parse(gtf, GffParser.GffFormat.GTF));
OncologyAnalyzer.ArribaRun run = OncologyAnalyzer.RunArriba(
    [("chr1", sequence1), ("chr2", sequence2)], genes, SequenceIO.ReadSam(new StringReader(sam))); // options: new OncologyAnalyzer.ArribaOptions { Blacklist = lines, ... }

OncologyAnalyzer.ArribaFusionEvent fusion = run.Remaining.Single();
// A (chr1:1200) :: B (chr2:2201); positions are 0-based: Breakpoint1 = 1199, Breakpoint2 = 2200; names: run.Reads.ContigNames[fusion.Contig1]
// SplitReads1 = 8, SplitReads2 = 12, DiscordantMates = 2, both breakpoints at splice sites, EValue = 0.0016 (cutoff 0.3), Confidence = High, TranscriptStartsInGene1 = true
```

| Stage (`run.Stages`) | Count |
|---|---|
| `read_chimeric_alignments` ... `low_entropy` | 22 fragments |
| `find_fusions` ... `min_support` | 3 events: the junction, and one for each discordant pair (`chr1:1178`/`chr2:2239`, `chr1:1170`/`chr2:2231`), which could also come from a breakpoint next to its mates |
| `relative_support` | 1; the other two have an e-value of 2.2 and are in `run.Discarded` |
| `internal_tandem_duplication` ... `isoforms` | 1 |

Arriba v2.5.1 gives the same line for the same files. The test `WorkedExample_FusionOfTwoGenes` builds the files, runs the example and compares it with the output of the original.

```csharp
OncologyAnalyzer.WriteArribaOutput(Console.Out, run);                       // fusions.tsv: header and one line
OncologyAnalyzer.ArribaOutputRow row = OncologyAnalyzer.GetArribaOutputRows(run).Single();
// Gene1 = "A", Gene2 = "B", Breakpoint1 = "chr1:1200", Breakpoint2 = "chr2:2201", Site1 = Site2 = "exon/splice-site", Type = "translocation", Coverage1 = 15, Coverage2 = 22
// TranscriptId1 = "A1", TranscriptId2 = "B1", ReadingFrame = "." and PeptideSequence = "." (the annotation has no CDS)
// FusionTranscript = 57 bases of A, "...", 80 bases of A up to chr1:1200, "|", 88 bases of B from chr2:2201 on, "...", 59 bases of B
```

`...` are the bases of the two exons that no supporting read covers. The test is `GetArribaOutputRows_WorkedExample`.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_DetectFusions_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_DetectFusions_Tests.cs) — covers `INV-01`–`INV-05`; `OncologyAnalyzer_DetectFusions_*_Tests.cs` compare each stage with the executed scripts
- `OncologyAnalyzer_StarFusionPredict_Tests.cs`: from the junction file to the final table against the executed scripts, reader, bases at the breakpoint; `OncologyAnalyzer_StarFusionTable_Tests.cs`: the final table from given candidates; `OncologyAnalyzer_StarFusionOutput_Tests.cs`: annotations, coding effect, tables
- `OncologyAnalyzer_FusionScripts_Tests.cs`: VCF file, exon numbers, supporting alignments, viruses and single cells against the executed scripts
- `OncologyAnalyzer_ArribaOutput_Tests.cs`, `OncologyAnalyzer_ArribaPipeline_Tests.cs`, `OncologyAnalyzer_ArribaFindFusions_Tests.cs`, `OncologyAnalyzer_ArribaChain_Tests.cs`: the Arriba stages against the executed original: the output files, the events from SAM records, from chimeric alignments and from events
- Generators of the reference data: [TestData/Oncology/README.md](../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Oncology/README.md)
- Evidence: [ONCO-FUSION-001-Evidence.md](../../../docs/Evidence/ONCO-FUSION-001-Evidence.md)

## 8. References

1. Haas BJ, Dobin A, Li B, Stransky N, Pochet N, Regev A. 2019. Accuracy assessment of fusion transcript detection via read-mapping and de novo fusion transcript assembly-based methods. *Genome Biology* 20:213. https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1842-9
2. Haas BJ, Dobin A, Stransky N, et al. 2017. STAR-Fusion: Fast and Accurate Fusion Transcript Detection from RNA-Seq. *bioRxiv* 120295. https://www.biorxiv.org/content/10.1101/120295
3. STAR-Fusion source: `STAR-Fusion`, `util/STAR-Fusion.map_chimeric_reads_to_genes`, `util/STAR-Fusion.handle_multimapping_reads`, `util/STAR-Fusion.predict`, `util/append_breakpoint_junction_info.pl`, `util/STAR-Fusion.filter`, `PerlLib/FusionEM.pm` (https://github.com/STAR-Fusion/STAR-Fusion) and FusionFilter: `util/blast_filter.pl`, `util/promiscuity_filter.pl`, `lib/Gene_overlap_check.pm` (https://github.com/FusionFilter/FusionFilter); FusionAnnotator: `FusionAnnotator`, `util/fusion_to_coding_region_effect.pl`, `util/FusionCodingEffect.pm` (https://github.com/FusionAnnotator/FusionAnnotator); ctat-genome-lib-builder: `util/build_fusion_annot_db_index.pl`, `util/index_blast_pairs.pl`, `util/build_prot_info_db.pl`, `util/index_pfam_domain_info.pl` (https://github.com/TrinityCTAT/ctat-genome-lib-builder)
4. Uhrig S, Ellermann J, Walther T, et al. 2021. Accurate and efficient detection of gene fusions from RNA sequencing data. *Genome Research* 31(3):448–460. https://pmc.ncbi.nlm.nih.gov/articles/PMC7919457/
5. Arriba output-file documentation (split_reads1/split_reads2/discordant_mates; reading_frame). https://github.com/suhrig/arriba/wiki/05-Output-files
6. Genomics England. 2021. Improving how we report gene fusion productivity. https://www.genomicsengland.co.uk/blog/gene-fusion-reporting
7. Wikipedia. Reading frame (citing Badger JH, Olsen GJ. 1999. *Mol Biol Evol* 16(4):512–524; Lodish, *Molecular Cell Biology* 6th ed., p.121). https://en.wikipedia.org/wiki/Reading_frame
