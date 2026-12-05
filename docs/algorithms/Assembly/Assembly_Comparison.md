# Assembly Comparison (Mash k-mer Similarity and nucmer-style MUM Blocks)

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-COMPARE-001 |
| Related Projects | Seqeron.Genomics.Chromosome (uses `KmerAnalyzer`, the suffix-tree MUM finder) |
| Implementation Status | `CompareAssemblies`: Production. `FindSyntenicBlocks`: nucmer front end (anchors + clustering); `NucmerAlign` + `DeltaFilter`: nucmer anchor extension and delta-filter (section 6.4) |
| Last Reviewed | 2026-12-05 |

## 1. Overview

Two complementary comparisons of a reference and a query assembly:

- `CompareAssemblies`: alignment-free whole-assembly similarity from exact, strand-collapsed k-mer sets (Mash / sourmash model): Jaccard index, Mash distance, containment [1][2].
- `FindSyntenicBlocks`: collinear blocks as MUMmer's `nucmer` finds them before extension (extension: `NucmerAlign`, section 6.4): maximal unique matches (MUMs) are anchors, clustered by the `mgaps` algorithm [3][4].

## 2. Scientific / Formal Basis

### 2.1 k-mer comparison

All contigs of an assembly are pooled into one set (one genome, as `mash sketch` of a multi-FASTA); k-mers never span contigs. k-mers are canonical `min(w, RC(w))`; any window with a non-ACGT symbol is skipped (Mash `addMinHashes`). With sets K1, K2:

- Jaccard `J = |K1 ∩ K2| / |K1 ∪ K2|` (Ondov 2016 eq. 1);
- Mash distance `D = −(1/k)·ln(2J/(1+J))` (eq. 4), identical sets (also both empty) → 0, no shared k-mer → 1 (Mash `CommandDistance.cpp`) [1];
- containment `C(Ki, Kj) = |K1 ∩ K2| / |Ki|` (Koslicki & Zabeti 2019; sourmash `--containment`) [2].

### 2.2 nucmer front end

Assembly 1 is the reference, assembly 2 the query. nucmer indexes all reference records as **one pooled text**; for each query record and strand the MUMs of length ≥ `kmerSize` (nucmer `-l`, default 20; unique in the reference = `--mumreference`, or in both = `--mum` with `uniqueInBoth`) are found with the library suffix tree. `mgaps` (MUMmer 4 `src/tigr/mgaps.cc`, `include/mummer/mgaps.hh`) then: filters repeat-internal anchors (`Filter_Matches`); links anchors whose gap is ≤ `maxGap` (`-g`, 90) and whose diagonals differ by at most `max(diagonalDifference, diagonalFactor·gap)` (`-D` 5, `-d` 0.12) with union-find; repeatedly extracts the best colinear chain of each component (`Process_Cluster`, score = Σ length − overlap − diagonal drift). A chain whose **summed anchor length** ≥ `minBlockSize` (`-c`, 65) is reported; only afterwards is the chain cut into one block per reference record (`append_cluster`, with the `Simple_Adj` overlap trim) [3][4].

### 2.3 Invariants

| ID | Invariant |
|----|-----------|
| INV-1 | `0 ≤ J ≤ 1`, `D ≥ 0`; `J = 1` ⇒ `D = 0`; `J = 0` ⇒ `D = 1`; containment is asymmetric |
| INV-2 | Mash values are identical for a sequence and its reverse complement (canonical k-mers) |
| INV-3 | A block's `IsInverted` is true iff it matches the reverse-complement strand of the query |
| INV-4 | A sequence repeated in two reference records is not a MUM (uniqueness is over the pooled reference) |

## 3. Contract

### 3.1 Parameters

| Method | Parameter (default) | Meaning |
|--------|---------------------|---------|
| `CompareAssemblies` | `assembly1`, `assembly2`, `name1`, `name2`, `kmerSize` 21 | k = Mash default 21; must be > 0 (`ArgumentOutOfRangeException`); null assembly → `ArgumentNullException` |
| `FindSyntenicBlocks` | `minBlockSize` 65 (`-c`), `kmerSize` 20 (`-l`, minimum MUM length), `maxGap` 90 (`-g`), `diagonalFactor` 0.12 (`-d`), `diagonalDifference` 5 (`-D`), `uniqueInBoth` false (`--mum`) | all must be ≥ 0 (size parameters > 0) |

### 3.2 Output

`AssemblyComparison(Assembly1Name, Assembly2Name, KmerSize, DistinctKmers1, DistinctKmers2, SharedKmers, Containment1, Containment2, JaccardIndex, MashDistance)`. `FindSyntenicBlocks` yields `(Seq1, Start1, End1, Seq2, Start2, End2, IsInverted)` with **0-based inclusive** forward-strand coordinates, ordered by reference sequence (input order), `Start1`, then `Start2`; a block spans first anchor start to last anchor end.

## 4. Algorithm and Complexity

`CompareAssemblies`: `KmerAnalyzer.DistinctKmers` (canonical, ACGT-only) per contig into one set per assembly; intersect by probing the smaller set; O(total length) expected time, O(distinct k-mers) space. `FindSyntenicBlocks`: suffix-tree MUM search per (reference text, query record, strand) (linear-time construction and matching in the tree), then `mgaps` clustering: sorting plus union-find over the anchors and, per component, the ported chain-extraction DP, which is quadratic in the anchors of that component in the worst case. Not benchmarked on whole genomes.

## 5. Implementation Notes

**Location:** [GenomeAssemblyAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs), region "Assembly Comparison" (`MgapsClusterer` is the literal `mgaps` port). MCP: `compare_assemblies`, `find_syntenic_blocks_assemblies`, `nucmer_align_assemblies`, `delta_filter_alignments`, `evaluate_assembly_reference` (`extend`), `show_snps_assemblies`. show-snps and the QUAST edit counts: `GenomeAssemblyAnalyzer.QuastSnps.cs`, `GenomeAssemblyAnalyzer.QuastModes.cs`. Extension and delta-filter: `GenomeAssemblyAnalyzer.AnchorExtension.cs`.

**Not a duplicate of gene-order synteny.** `ComparativeGenomics.FindSyntenicBlocks` (MCScanX on orthologous gene pairs) takes gene orders; this method takes raw sequence and exact unique anchors.

**Documented differences from nucmer 4.** (1) nucmer replaces `n` in the reference by random bases; here every non-ACGT symbol never matches (MUMmer 3 `mummer -n`). (2) Faithful quirk: an inversion shorter than `maxGap` with equal diagonals on both sides is bridged by mgaps into the surrounding forward block while still being reported as its own inverted block. (3) `CompareAssemblies` compares the exact sets (no sketch error); the Mash bottom-s sketch is the opt-in `CompareAssembliesMinHash` (section 6.5).

**Verification.** 600/600 random and planted cases: `CompareAssemblies` (counts, J, D, containment to 1e-12) and `FindSyntenicBlocks` (every coordinate and strand; 1037 blocks, 222 inverted) equal the Python oracle; MUMs are checked against a brute-force implementation of the MUM definition. The real `mgaps` binary was not compiled (environment refusal); the oracle is a literal port (hand-off: `docs/Validation/review-2026-09/R1-WP13-binaries-handoff.md` (superseded by `docs/Validation/review-2026-09/B10-binaries-handoff.md`, one container for all binaries)). Hand values: `ACGTACGT` vs `ACGTAAAA`, k 4 → shared 2, J 1/3, D = ln2/4 = 0.173287; `A^100` vs `C^100`, k 21 → J 0, D 1; `A+RC(B)+C+D` (150-bp random segments, 20/65) → blocks `[0,149]+`, `[150,299]−`, `[300,599]+`.

## 6. Edge Cases and Limitations

| Case | Behaviour |
|------|-----------|
| Both assemblies empty / identical sets | `J = 0` for empty (no union), `D = 0` (shared = union) |
| No shared k-mer | `J = 0`, `D = 1` |
| Insertion longer than `maxGap` between collinear parts | block is split |
| Sequence repeated in two reference records | not a MUM, no block |
| Chain crossing a reference-record boundary | two blocks, one per record (each run kept even if shorter than `-c`) |

**Limitations (not implemented).**
- **QUAST reference evaluation: see section 6.6 for the remaining unported parts.** `AnalyzeAssemblyAgainstReference` / `FindReferenceAlignments` use the extended nucmer alignments with real block identity by default (`extend: true`, section 6.4; QUAST ≤ 4.x runs nucmer with extension and QUAST ≥ 5 uses minimap2, both with real identity, A20-4); the explicit `extend: false` mode keeps MUM-cluster blocks with identity 100 (`nucmer --noextend`). Per-base mismatch/indel counts, `--large`, `--fragmented`, `--sv-bed` and `--features` are ported (section 6.6, R4-WP6); the combined-reference (metaQUAST) mode and the read-based SV calling are not (section 6.6). `QuastOptions.AmbiguityUsage` (`none`/`one`/`all`, MCP `ambiguityUsage`, QUAST default `one`) and the > 100-alignments-per-contig speed-up (`BSS_critical_number_of_aligns` = 100: solid-alignment (PSA) pruning and skipped ambiguity check unless `all`; exact search at or below 100) are ported from `analyze_contigs.py` / `best_set_selection.py` and verified against `quast_misassembly_oracle.py genamb` (108 cases).
- Pairwise only; no multiple-genome (`promer`, protein-level) comparison; `uniqueInBoth` and the strand handling are the only match-type options (no `--maxmatch`; `promer` not ported); `NucmerOptions.ForwardOnly` / `ReverseOnly` = `-f` / `-r` (MUMmer 4 `nucmer.cc`: only the forward / only the reverse-complemented query is clustered; conflicting; oracle `nucmer_strand_oracle.py`, MCP `forwardOnly` / `reverseOnly`).
- The `CompareAssemblies` Mash distance is the exact-set value (the sketch estimate is `CompareAssembliesMinHash`); its mutation-rate interpretation holds only for similar genomes of comparable size. `CompareAssemblies` itself reports no alignment statistics - `Dnadiff` (section 6.5) does.

### 6.3 QUAST reference-based evaluation (R1-WP26, A14-1)

MCP: `evaluate_assembly_reference` (computes or accepts alignments) and, for caller-supplied alignments only, `analyze_reference_alignments` (R2-WP6, A19-26).

`GenomeAssemblyAnalyzer.AnalyzeReferenceAlignments(reference, assembly, alignments, QuastOptions?)` (and `AnalyzeAssemblyAgainstReference`, which takes the alignments from `FindReferenceAlignments` = `FindSyntenicBlocks` converted to QUAST coords) is a port of ablab/quast `analyze_contigs.py`, `analyze_misassemblies.py`, `best_set_selection.py`, `contigs_analyzer.py`, `save_results.py`, `aligned_stats.py`, `N50.py`.

- Alignments shorter than `--min-alignment` (65) or below `--min-identity` (95) are dropped. A contig whose best alignment covers > 99 % (or all but < 10 bases) uses it alone; otherwise the best *set* of alignments is selected by QUAST's dynamic programme (score = length × identity/100 minus extensive 250-capped / local 25-capped / scaffold 5 penalties and overlap penalty, then the `heapq` search of sets within `--ambiguity-score` 0.99). Ambiguous contigs (several equally good alignments or sets): `--ambiguity-usage none` skips them (best-set case: `AmbiguousExtraBases` −= contig length − uncovered), `one` uses the best alignment/set, `all` also adds the other alignments to the reference coverage and counts their bases as `AmbiguousExtraBases` (duplication ratio = (aligned + internal overlap + extra) / covered reference).
- Consecutive alignments of a contig (ordered by contig end) are classified with inconsistency = reference distance − contig distance: **translocation** (different reference sequences), **relocation** (|inconsistency| > `--extensive-mis-size` 1000), **inversion** (different strands); a gap of ≥ 10 N with |inconsistency| ≤ `--scaffold-gap-max-size` (10000 in `qconfig.py`) is a scaffold-gap size error (not a misassembly); |inconsistency| < `--local-mis-size` 200 with a short unaligned stretch is an indel/mismatch stretch; anything else a **local misassembly**. Internal overlaps are trimmed from the shorter alignment. Circular references (QUAST prokaryote default, `CircularReference`) use the shorter wrap-around distance.
- Contigs are cut into **aligned blocks** at extensive misassemblies (and at local ones with `StrictNA`); **NA50/LA50** = N50/L50 of the blocks against the total assembly length, **NGA50/LGA50** against the total reference length (`N50.py NG50_and_LG50`, 0 where QUAST returns `None`). **Genome fraction** = reference bases covered by the used alignments (N excluded) / reference length without N; **duplication ratio** = (aligned assembly bases + misassembly internal overlap + ambiguous extra bases) / covered reference bases.
- Verified against `tools/review/oracles/B10/quast_misassembly_oracle.py` (independent Python port): 220 random cases all equal, plus hand-derivable cases.

### 6.4 nucmer anchor extension and delta-filter (R1-WP24, A13-3 / A13-4)

`GenomeAssemblyAnalyzer.NucmerAlign(reference, assembly, NucmerOptions?)` runs the whole nucmer pipeline: MUM anchors and mgaps clusters (section above), then the `postnuc` extension (`merge_syntenys::extendClusters`) and returns `NucmerAlignment` delta records: 1-based `ReferenceStart/End`, `QueryStart/End` (`QueryStart > QueryEnd` = reverse strand), `Errors`, `SimilarityErrors`, `NonAlphas`, the delta-encoded indels, and `Identity` = (total − Errors)/total · 100 with total = |eR − sR| + 1 + number of negative deltas (`DeltaAlignment_t::read`).

- **Extension** (literal port of `postnuc.cc` / `sw_align.cc`): consecutive matches of a cluster are joined by `alignTarget`; each cluster end is extended towards the closest/best following (backward: preceding) cluster of the same strand (`getForwardTargetCluster`, `getReverseTargetAlignment`: reachable when `greater < breakLen` or `lesser·3 + (greater − lesser)·(−7) ≥ 0`) or, if none, as far as the score allows to the sequence end (`OPTIMAL`; `--nooptimize` = `SEQEND`); reaching the neighbour fuses the alignments; shadowed clusters are dropped (`--nosimplify` keeps them); 10 000-base cap per step. The aligner is MUMmer's anti-diagonal affine-gap engine (match +3, mismatch −7, gap open −10, extend −7, nodes further than 3·`-b` below the best are trimmed, search ends after `-b` = 200 diagonals without improvement; `--banded` = hard band), not a full Smith-Waterman, so results equal nucmer's. `parseDelta` derives the error counts.
- **delta-filter** (`DeltaFilter(alignments, DeltaFilterOptions)`): `-i` identity, `-l` length (streamed on the float identity, as `FilterDelta`), `-u` uniqueness, `-q` / `-r` / `-g` LIS, `-m` many-to-many, `-1` one-to-one, `-o` maximum overlap, `-e` epsilon; order of operations `-i -l -u -q -r -g -m -1`. LIS scores are `(len − overlap)·identity²`, ties by alignment distance; with epsilon < 0 the equally good set member is picked with glibc `rand()` after `srand(1)` (reproduced), output order as `outputDelta` (queries in ordinal order). `std::sort` instability for fully equal keys is replaced by input order.
- **QUAST wiring.** `FindReferenceAlignments(…, extend: true[, nucmer, deltaFilter])` and `AnalyzeAssemblyAgainstReference(…, extend: true[, deltaFilter])` feed the extended alignments with real identity to the QUAST analysis, so `--min-identity` is effective. `extend: true` is the default (A20-4); `extend: false` is the explicit no-extension mode.
- **Differences from the nucmer binary.** Non-ACGT symbols never seed anchors (nucmer 4 randomises reference `n`); no `--maxmatch` anchors, no SAM output (`-f`/`-r` are `NucmerOptions.ForwardOnly`/`ReverseOnly`); the reference N→random replacement does not take place in the extension either (the original letters are aligned).
- **Verification.** Oracle `tools/review/oracles/B10/nucmer_extend_oracle.py` (independent transcription of `sw_align.cc`, `postnuc.cc`, `delta.cc`, `delta-filter.cc`): 14 planted single-cluster extension cases (coordinates, errors, similarity errors, delta, total) and 24 delta-filter cases (libc `rand()` through ctypes) equal the C# results; the aligner path scores equal Biopython `PairwiseAligner` (global, 3/−7, open −10, extend −7) on 200 random pairs. The nucmer / delta-filter binaries were not built (campaign rule).

### 6.6 show-snps, QUAST mismatch / indel counts and QUAST modes (R4-WP6, A21-27 / A21-28)

**`ShowSnps(alignments, reference, query, ShowSnpsOptions?)`** + **`FormatShowSnps`** (`GenomeAssemblyAnalyzer.QuastSnps.cs`; MCP `show_snps_assemblies`): literal port of MUMmer 4 `show-snps.cc` `FindSNPs` / `CheckSNPs` / `PrintHuman` / `PrintTabular` for the nucmer data type over `NucmerAlignment.Delta`. A delta +d = d-1 aligned columns then a reference base with no query partner (record `R .`), -d = an extra query base (`. Q`); a difference is a SNP unless `CompareIUPAC` says the symbols are compatible (N/X wildcards, ambiguity-code intersection; case-insensitive). Records carry `[P1] [SUB] [P2]`, `[BUFF]` (1 + distance to the alignment end, lowered to the distance to the previous / next record of the same alignment in the sorted sequence: reference with the default and `-r`, query with `-q`), `[DIST]`, `[R] [Q]` (alignments covering the position - 1, counters saturating at 255, over every input alignment), `[FRM]` (1 / -1) and `-x` context. Flags `-C -I -q -r -x -l -T -H` as the tool (`ShowSnpsOptions`); `-S` is the caller choosing the alignments. `Dnadiff` now calls this method (`-rlTHC`; the private duplicate was removed). Not reproduced: the uninitialised `ref_cov[0]` of C++ for an indel record at position 0 (reported as -1) and `std::sort` order of records equal in all four keys (impossible inside one alignment).

**Mismatch / indel report fields.** `AnalyzeReferenceAlignments` / `AnalyzeAssemblyAgainstReference` count as QUAST master `contigs_analyzer.analyze_coverage` does: for every used alignment the minimap2-style `cs` string is walked (`*` mismatch with neither base N, `+` insertion, `-` deletion, one indel event per `+`/`-` op) and added to the local-misassembly stretches counted while classifying contigs (`analyze_misassemblies.process_misassembled_contig`: inconsistency 0 = a stretch of mismatches = the non-N contig bases between the alignments; otherwise one indel of `|inconsistency|` bases with `max(0, non-N bases - indel length)` mismatches). nucmer alignments have no CIGAR, so `ReferenceAlignment.Delta` (carried by `FindReferenceAlignments`) is decoded as show-snps does into a cs string (runs of consecutive single-base delta entries of one sign form one indel - as minimap2 merges them and as QUAST 4.6.3 counts consecutive show-snps rows); `exclude_internal_overlaps` then cuts that cs string (`__shift_cigar`, reproduced including its Python slicing arithmetic and the `if new_end` falsiness of 0) and shifts the reference end by the cut indel length. Alignments without a delta contribute nothing (QUAST without a CIGAR; `EditCountsAvailable` = false). Report: `Mismatches`, `InsertedBases`, `DeletedBases`, `IndelLengths` (`Indels`, `IndelsLength`, `ShortIndels` <= 5, `LongIndels` > 5 bp = QUAST `SHORT_INDEL_THRESHOLD`), `MismatchesPer100Kbp` / `IndelsPer100Kbp` = count x 100000 / raw aligned assembly bases (`save_results.py`: `SUBSERROR`, `INDELSERROR`, only when reference bases are covered) and `UncalledBases` / `NsPer100Kbp` (`basic_stats.py`: N count x 100000 / assembly length). QUAST 4.6.3 differs in two places: its `analyze_coverage` reads `show-snps -S -T -H` rows and re-trims overlaps on the reference with a +-2 base contig-position check, and its denominator is the reference-covered base count (`region_covered`); the engine here is the master analysis the earlier work packages ported, so master is followed.

**Modes** (`QuastOptions`): `Large` = the `--large` preset - `set_large_genome_parameters` (`prokaryote = False` = `CircularReference` false, `analyze_gaps`/`show_snps` off), `LARGE_EXTENSIVE_MIS_THRESHOLD` 7000, `LARGE_MIN_ALIGNMENT` 500, `LARGE_MIN_CONTIG` 3000 (`MinContig`, contigs shorter are removed before the analysis; default 0 = off), plus the possible-transposable-element rule `detect_potential_mge` (`LargeGenome`: two consecutive extensive misassemblies of one type around a segment <= the extensive size that rejoin within the extensive size are not misassemblies, counted in `PossibleTransposableElements`). All other thresholds keep their defaults - local 200, scaffold gap 10000, unaligned part 500, ambiguity 0.99 / one (the audit text guessed 100000 / 2000: `qconfig.py` and `options_parser.py` say otherwise). `--fragmented` (`FragmentedReference`, `FragmentedMaxIndent` 200 = `local_misassembly_min_length` at import, validated in [0, extensive]): `is_fragmented_ref_fake_translocation` - different reference records with both border gaps (`__get_border_gaps`) within the indent are no misassembly (inconsistency = sum of the gaps; both gaps 0 = `FragmentedMisassemblies`); also used inside the best-set scoring; `is_cyclic = prokaryote and not check_for_fragmented_ref`. `--sv-bed` (`StructuralVariations`, `ParseStructuralVariationsBed`): `find_all_sv` / `check_sv` (confidence interval 100, 250 for `QuastDEL`, relocation merging of consecutive deletions within extensive/4) - a matching junction is no misassembly and counts in `MatchedStructuralVariations` (also in best-set scoring: no penalty). `-g/--features` (`Features`, `ParseQuastFeatures` for GFF / BED / TXT): `genome_analyzer.py` - contigs longest first, a feature is complete when one used alignment contains it, partial at >= `FeatureMinOverlap` (100) bases of overlap; a single reference with features of one other name is renamed (`chromosomes_names_dict`). Output of the extensive misassemblies as QUAST GFF3 (`FormatMisassembliesGff`, `GFF3Entry`).

**Out of scope, with the source evidence.** (1) Combined reference / metaQUAST (`is_combined_ref`, `ref_labels_by_chromosomes`, interspecies translocations, `--references-list`): defined only by `metaquast.py` / `search_references_meta.py`, which download genomes from NCBI and BLAST-search the assembly (network + BLAST database); plain `quast.py` always runs with `is_combined_ref = False`. (2) `structural_variations.bed` *output*: produced by `sv_calling.py` from read alignments with bwa, samtools and Manta (external tools and reads); QUAST's own reference-based output of misassembly breakpoints is the GFF above (`.mis_contigs.gff`) and the SV BED is an *input* (`--sv-bed`). (3) Gene finding (`-f`: GeneMark.hmm / GeneMarkS / GeneMark-ES, Glimmer), `--rna-finding` (Barrnap), `--conserved-genes-finding` (BUSCO): external predictors with trained models; only the feature coverage of a supplied feature file needs none and is ported. (4) The NCBI gene-list feature format (`parse_ncbi`) is not parsed.

**Verification (R4-WP6).** `show_snps_oracle.py` (independent Python transcription of show-snps.cc over delta text + FASTA text): 170 generated cases x 6 flag sets (-C -T -H, -q -l -x 3, -I -x 2 -T, -r -T -l -x 1, -q -C -I -x 5 -H, default) - 5501+ records, SNPs, indels, consecutive indels, N / IUPAC symbols, reverse queries, reversed references, overlapping alignments - text equal. `quast_misassembly_oracle.py genwp6` (extended in place: cs strings, `shift_cigar`, `detect_potential_mge`, fragmented, `check_sv`, features, rates): 160 cases per kind (snps, large, frag, sv, feat) with real sequences and planted deltas - every report field, the aligned block lengths and the GFF equal. Hand cases in `GenomeAssemblyAnalyzer_QuastEdits_Tests`. The QUAST code was read, never executed.

## 7. Examples and Related Material

```csharp
var cmp = GenomeAssemblyAnalyzer.CompareAssemblies(asmA, asmB, "A", "B", kmerSize: 21);
// cmp.JaccardIndex, cmp.MashDistance, cmp.Containment1
var blocks = GenomeAssemblyAnalyzer.FindSyntenicBlocks(asmA, asmB); // nucmer defaults -c 65 -l 20 -g 90
```

- Tests: [GenomeAssemblyAnalyzer_ShowSnps_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/GenomeAssemblyAnalyzer_ShowSnps_Tests.cs); [GenomeAssemblyAnalyzer_QuastEdits_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/GenomeAssemblyAnalyzer_QuastEdits_Tests.cs); [GenomeAssemblyAnalyzer_NucmerExtension_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/GenomeAssemblyAnalyzer_NucmerExtension_Tests.cs); [GenomeAssemblyAnalyzer_AssemblyCompare_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/GenomeAssemblyAnalyzer_AssemblyCompare_Tests.cs); MCP `CompareAssembliesTests`, `FindSyntenicBlocksAssembliesTests`.
- Evidence: [ASSEMBLY-COMPARE-001-Evidence.md](../../../docs/Evidence/ASSEMBLY-COMPARE-001-Evidence.md); TestSpec: [ASSEMBLY-COMPARE-001.md](../../../tests/TestSpecs/ASSEMBLY-COMPARE-001.md).

## 8. References

1. Ondov BD et al. 2016. Mash. Genome Biol 17:132. https://doi.org/10.1186/s13059-016-0997-x
2. Koslicki D, Zabeti H. 2019. Improving MinHash via the containment index. Appl Math Comput 354:206-215.
3. Delcher AL et al. 2002. Fast algorithms for large-scale genome alignment and comparison. Nucleic Acids Res 30(11):2478-2483.
4. Marçais G et al. 2018. MUMmer4. PLoS Comput Biol 14(1):e1005944; `src/tigr/mgaps.cc`, `src/umd/nucmer_cmdline.yaggo`. https://github.com/mummer4/mummer

### 6.5 dnadiff statistics and Mash sketch comparison (R1-WP25, A13-5 / A13-6)

**`GenomeAssemblyAnalyzer.Dnadiff(reference, query, DnadiffOptions?)`** (also `Dnadiff(alignments, reference, query, options)` for given nucmer alignments; `FormatDelta` writes the `.delta` text) returns the typed content of a MUMmer 4 `dnadiff` `.report` (`GenomeAssemblyAnalyzer.Dnadiff.cs`; port of `dnadiff.pl` `MakeReport`, `show-coords -rclTH`, `show-snps -rlTHC`, `show-diff -r/-q`):

- alignments = `NucmerAlign` filtered by `DeltaFilter` `-1` (1-to-1) and `-m` (M-to-M), as `dnadiff.pl` runs `delta-filter -1` / `-m`;
- `[Alignments]`: count, total reference/query span (|e - s| + 1), averages, `AvgIdentity` = Σ(idy/100 · (lenR + lenQ)) / Σ(lenR + lenQ) · 100 with idy as `show-coords` prints it (two decimals, capped at 99.99 unless exactly 100);
- `Breakpoints`: M-to-M alignment ends that are not a sequence end; `Relocations` / `Translocations` / `Inversions` = `show-diff` `JMP` / `SEQ` / `INV` rows (walk of the RLIS (`-r`) or QLIS (`-q`) cover with the other side's order: `JMP` same strand but not consecutive, `INV` strand change, `SEQ` another partner record, `DUP` alignment outside the other LIS, `GAP` consecutive alignments, `BRK` other unaligned stretch); `Insertions` = rows with inserted length > 0 (GAP: max(gap, gap difference)), `TandemIns` = GAP rows with both gaps <= 0 and positive difference;
- `AlignedBases` = lengths of the records with an M-to-M alignment minus every positive row length except `DUP` (the `dnadiff.pl` accounting); aligned/unaligned records are listed;
- `TotalSNPs` / `TotalIndels` (+ `G` = buffer >= 20): `show-snps` positions on the 1-to-1 alignments from the delta (IUPAC-compatible differences and `N`/`X` are no SNP; positions covered by more than one alignment on either side are dropped, `-C`), counted per reference/query symbol pair (`.` = indel).

Differences: `std::sort` ties (equal start) keep input order (C++ unstable); the partner order of `SEQ` follows ordinal ids (C++ orders by node address); `delta-filter` random picks reproduce glibc `rand()` (see 6.4). Verification: 13 random multi-record cases (SNPs, indels, inversion, relocation, duplication, unique insertions, translocation, reverse-complemented and unaligned records) equal `tools/review/oracles/B10/dnadiff_oracle.py` (independent Python transcription of the four programs run over the delta text written by `FormatDelta`) in every report field and every `show-diff` row; the real `dnadiff` binary was not built (policy: no building of downloaded third-party code), the oracle is a literal transcription of the sources opened on raw.githubusercontent.com.

**`GenomeAssemblyAnalyzer.CompareAssembliesMinHash(assembly1, assembly2, name1, name2, k = 21, sketchSize = 1000, seed = 42)`** (opt-in; `CompareAssemblies` stays the exact default): both assemblies are sketched with `KmerAnalyzer.CreateMinHashSketch` (canonical k-mers of all contigs, MurmurHash3_x64_128 seed 42, h1 for k >= 17 else its low 32 bits, bottom-s of the distinct hashes) and compared with `KmerAnalyzer.CompareMinHashSketches` (Mash `CommandDistance.cpp` merge: x shared of the first s union hashes, `j = x/s`, `D = -ln(2j/(1+j))/k`, x = s -> 0, x = 0 -> 1, binomial p-value). No private copy of the hash or the merge. Verified against `tools/review/oracles/B10/minhash_assembly_oracle.py` (pip `mmh3` 5.3.2 hashes, own canonical k-mers / sketch / merge): 24 random two-assembly cases (k 8..31, s 30..1000, seeds 42 and 7, multi-contig, N runs, reverse strand) equal in length, sketch sizes, x, denominator, J and D; 8 MurmurHash3 vectors equal mmh3. MCP: `dnadiff_assemblies`, `compare_assemblies_minhash`.
