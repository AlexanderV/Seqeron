# Evidence Artifact: ASSEMBLY-COMPARE-001

**Test Unit ID:** ASSEMBLY-COMPARE-001
**Algorithm:** Assembly comparison (`GenomeAssemblyAnalyzer.CompareAssemblies`, `AssemblyComparison`) and syntenic blocks (`GenomeAssemblyAnalyzer.FindSyntenicBlocks`; MCP `compare_assemblies`, `find_syntenic_blocks_assemblies`)
**Date Collected:** 2026-11-25 (B10 sweep U4)

---

## What the old code computed (and why it was replaced)

- `CompareAssemblies`: forward-strand distinct k-mers (only `N` windows skipped), `AlignedFraction1/2` = shared / distinct per assembly, `SequenceIdentity` = their arithmetic mean (no source), `Breakpoints/Inversions/Translocations` hard-coded 0. "Aligned" and "identity" are alignment concepts (dnadiff AlignedBases / AvgIdentity); a k-mer set ratio is neither. The sourced alignment-free quantities are the Mash Jaccard / distance and the containment index.
- `FindSyntenicBlocks`: every `kmerSize`-th k-mer of assembly 1 looked up in an index of assembly 2, anchors per target sequence sorted by position, a new block when a gap exceeds `minBlockSize` or the sign of the target step flips; block `End` = start of the last anchor (k-mer length missing); inversion = "second anchor moved backwards". No source for the grouping rule; repeat k-mers produced all-pairs anchors. The published model of "anchors → colinear blocks" for assemblies is MUMmer (MUMs + mgaps clustering).
- DUP_MAP §20: the Chromosome synteny functions are conceptual duplicates of gene-order synteny (`ComparativeGenomics.FindSyntenicBlocks`, MCScanX on orthologous gene pairs). They are NOT duplicates of this method: input here is raw sequence, anchors are exact unique matches. Left in place; the anchor finder is the canonical suffix-tree MUM finder (`ISuffixTreeAnalysis.FindMaximalUniqueMatches`, MUMmer 3 `-mum/-mumreference`) and the k-mer sets are `KmerAnalyzer.DistinctKmers(Canonical)`.

## Sources actually opened

### Mash (Ondov et al. 2016, Genome Biol 17:132) — via the project's canonical `KmerAnalyzer` (docs opened in MASH/KMER units; Mash `Sketch.cpp`/`CommandDistance.cpp` rules transcribed in `KmerAnalyzer.MashDistanceFromJaccard`)
J = |A∩B| / |A∪B| (eq. 1); D = −(1/k)·ln(2J/(1+J)) (eq. 4); shared = union → 0, no shared → 1; canonical k-mers, windows with non-ACGT skipped (Mash `addMinHashes`). A multi-FASTA is one genome for `mash sketch`. The paper itself was not re-opened in this session.
Containment |A∩B|/|A| (Koslicki & Zabeti 2019; sourmash `--containment`) via `KmerAnalyzer.ContainmentIndex` documentation.

### MUMmer 4 source (mummer4/mummer master), fetched with curl, neutral User-Agent
- `src/tigr/mgaps.cc` (`Filter_Matches`, printing) and `include/mummer/mgaps.hh` (`Cluster_each`, `Process_Cluster`, `ClusterMatches`, `UnionFind`, `Match_t`): read in full and ported literally (`MgapsClusterer`).
- `src/tigr/mgaps_main.cc`: standalone defaults (fixed separation 5, max separation 1000, min score 200, factor 0.05, `Use_Extents` false). nucmer's own defaults come from the nucmer usage text (WebSearch snippets of the MUMmer 3 manual and Debian `nucmer(1)`): `-l` 20, `-c` 65, `-g` 90, `--diagfactor` 0.12, `-D` 5, default `--mumreference`. `scripts/nucmer.pl` / the nucmer driver that maps these options onto `mgaps` could not be fetched, so the mapping (−c → min output score, −g → max separation, −d → separation factor, −D → fixed separation) and nucmer's use of sum-of-lengths instead of extents were **not verified from source** at that time — **verified in R1-WP13, see the addendum below**.
- `scripts/dnadiff.pl`, `src/tigr/delta-filter.cc`, `show-diff.cc`, `postnuc.cc` were fetched; only used to confirm that alignment-level statistics (aligned bases, AvgIdentity, breakpoints/inversions/relocations) are computed from nucmer **delta alignments** (after extension), which this library does not produce.
- Compiling the real `mgaps` as a reference binary was blocked by the sandbox (same as TRF in U3), so the oracle is a literal Python port; MUMs are checked against an independent brute-force implementation of the MUM definition (Delcher 1999 / Kurtz 2004): maximal exact match of length ≥ l whose string occurs once in the reference (and once in the query for `--mum`).
- Delcher et al. 2002 NAR 30:2478 and Marçais et al. 2018 PLoS Comput Biol 14:e1005944: cited for the model (MUM anchors → clustering → alignment; dnadiff reports); not opened.

## Decisions

1. N rule (B06 request): Mash/Jellyfish skip every window containing a non-ACGT symbol → `AcgtOnly`+`Canonical` counting, no private N-only loop. nucmer/mummer never match non-ACGT (`mummer -n`): such symbols are replaced by distinct non-matching placeholders on the two sides.
2. Strands: Mash is strand-collapsed (canonical); nucmer clusters forward and reverse-complement query matches separately.
3. Records/columns removed: `AlignedFraction*`, `Breakpoints`, `Inversions`, `Translocations`, `SequenceIdentity` (unsourced). New: `KmerSize`, `DistinctKmers1/2`, `SharedKmers`, `Containment1/2`, `JaccardIndex`, `MashDistance`.
4. Coordinates of blocks changed to 0-based **inclusive** ends of the first-anchor-start … last-anchor-end span (old End was the last anchor's start).

## Reference numbers (`tools/review/oracles/B10/compare_oracle.py`, `python3`)

- 600 random + planted cases (seed 7; 1–2 contigs of 60–220 bp; mutated copies at 0/2/8 %, reverse-complemented + inserted contigs, rotated halves, unrelated + repeats + N/n; k ∈ {4,6,8,11}, minMatch ∈ {8,10,12,15}, minBlock ∈ {15,30,65}): C# `CompareAssemblies` (counts, J, D, containment to 1e-12) and `FindSyntenicBlocks` (every coordinate and strand; 1037 blocks, 222 inverted) identical on **600/600**. 12 locked as `OracleCases` fixtures.
- Hand values: ACGTACGT vs ACGTAAAA, k 4 → canonical sets {ACGT,CGTA,GTAC} / {ACGT,CGTA,GTAA,TAAA,AAAA}, shared 2, J 1/3, D = ln2/4 = 0.173287; A^100 vs C^100, k 21 → J 0, D 1; planted inversion A+RC(B)+C+D (150-bp random segments, l 20, c 65) → [0,149]+, [150,299]−, [300,599]+; segment swap C+D+A+B → [0,299]→[300,599], [300,599]→[0,299]; a 614-bp insertion beyond maxGap 90 splits a block (gap rule).
- Observed faithful-nucmer quirk: an inversion shorter than maxGap (80 bp ≤ 90) with equal diagonals on both sides is bridged by mgaps into one forward block while still reported as its own inverted block.

## R1-WP1 addendum (2026-11-25): ASCII fold (A15-7, A11-6)

Sources opened: `Infrastructure/SequenceCase.cs` remarks (ASCII-only fold; B01 F21), `SequenceExtensions.IsValidDna` (IUPAC-IUB unambiguous DNA = Biopython `unambiguous_dna_letters`). `IsAcgt(span)` vs `IsValidDna(span)` differ only for lower-case input, which `FindRepetitiveRegions` has already upper-cased. Non-ACGT (incl. non-ASCII) symbols make a WindowMasker unit invalid exactly as `N` does (tests compare the result with the `N` variant). Note: `CalculateLocalQuality` passes the window to `SequenceComplexity.CalculateLinguisticComplexity`, which folds with `ToUpperInvariant` itself (B04 file, left as is; cross-batch note in the WP report).


## R1-WP13 addendum (2026-12-03): nucmer driver verified, defaults flipped, pooled reference (A13-1, A13-2, A13-7, A12-7)

Sources opened (raw.githubusercontent.com, neutral User-Agent `Seqeron-review/1.0`, read as text only, nothing built or run):
- MUMmer 4 (`mummer4/mummer` master): `src/umd/nucmer_cmdline.yaggo` (defaults and meaning: `-b` 200, `-c`/`--mincluster` 65 "minimum length of a cluster of matches", `-D`/`--diagdiff` 5, `-d`/`--diagfactor` 0.12, `-g`/`--maxgap` 90, `-l`/`--minmatch` 20, `-L` 0, default match type `--mumreference`);
  `src/umd/nucmer_main.cc` lines 77-90 (`opts.breaklen(-b).mincluster(-c).diagdiff(-D).diagfactor(-d).maxgap(-g).minmatch(-l)`, `--mum`/`--maxmatch`/`--forward`/`--reverse`/`--noextend`);
  `include/mummer/nucmer.hpp` `Options` (defaults `min_len(20)`, `fixed_separation(5)`, `max_separation(90)`, `min_output_score(65)`, `separation_factor(0.12)`, `use_extent(false)`, `break_len(200)`; `FileAligner::thread_align_file`) and `src/umd/nucmer.cc` (`SequenceAligner::align`, `append_cluster`);
  `include/mummer/mgaps.hh` `Cluster_each` / `Process_Cluster` (re-read: `score = Use_Extents ? hi - lo : total`, `total` = sum of `Len` of the best chain, `score >= Min_Output_Score` = output) and `src/tigr/mgaps.cc` `Print_Cluster`;
  `src/tigr/mgaps_main.cc` options (`-d` fixed diagonal difference, `-e` extents, `-f` fraction of separation, `-l` minimum length of cluster match, `-s` maximum separation);
  the original driver `scripts/nucmer_ori.pl` (usage text, line 343-347: `mummer $algo $mdir -l $size -n ... | mgaps -l $clus -s $gap -d $ddiff -f $dfrac`; `-c`=mincluster "minimum length of a cluster of matches (default 65)").
- Mash `src/mash/Command.cpp` line 168: `addAvailableOption("kmer", ... "K-mer size. Hashes will be based on strings of this many nucleotides. Canonical nucleotides are used by default ...", "21", 1, 32)`; also `CommandDistance.cpp` line 401 `distance = -log(2 * jaccard / (1. + jaccard)) / kmerSize` (the formula already used).

### A13-1 verified option mapping
| nucmer | mgaps / mummer | Library parameter | Port |
|---|---|---|---|
| `-c` mincluster 65 | `mgaps -l` = `Min_Output_Score` | `minBlockSize` | `MgapsClusterer(minOutputScore)` |
| `-g` maxgap 90 | `mgaps -s` = `Max_Separation` | `maxGap` | `maxSeparation` |
| `-D` diagdiff 5 | `mgaps -d` = `Fixed_Separation` | `diagonalDifference` | `fixedSeparation` |
| `-d` diagfactor 0.12 | `mgaps -f` = `Separation_Factor` | `diagonalFactor` | `separationFactor` |
| `-l` minmatch 20 | `mummer -l` (`min_len`) | `kmerSize` (minimum MUM length, wired to `FindMaximalUniqueMatches(minMatch)`) | |
| `--mumreference`/`--mum` | `findMAM_each` / `findMUM_each` | `uniqueInBoth` | |
The old port already matched this mapping. "Cluster length" is the **sum of the match lengths** of the best chain (`Use_Extents` is false in nucmer, `-e` of standalone mgaps would use the extent): confirmed. Two real mismatches were found and fixed:
1. **Pooled reference** (new finding). nucmer indexes all reference records as ONE text (`sequence_info`: records joined by a single separator) and finds the MAMs for each query record against that text: uniqueness is over the whole reference set, mgaps clusters the pooled coordinates (min score tested on the whole cluster), and only afterwards `append_cluster` cuts the chain into one cluster per reference record (a run of consecutive matches in one record; each run is output even if it is shorter than `-c`). The old port built one suffix tree per reference record. Now: one pooled text (single `#` separator that no query can match), chain cut per record. Effect: a sequence repeated in two reference records is no anchor; an anchor chain crossing a record boundary yields two blocks.
2. **`Simple_Adj` trim**. `append_cluster` (and `Print_Cluster`) report `Start1 + Simple_Adj, Start2 + Simple_Adj, Len - Simple_Adj` for the chain matches (head: 0). The port used raw starts; block `Start` is now the minimum over the adjusted starts (differs from the raw start only for overlapping anchors).
Still different from nucmer 4 (documented): nucmer 4 replaces `n` in the reference by random bases (`replace_n_random_letter`); the library never matches any non-ACGT symbol (MUMmer 3 `mummer -n`). No extension / delta (A13-3/4 are WP24).

### A13-2 defaults
`FindSyntenicBlocks` / MCP `find_syntenic_blocks_assemblies`: `minBlockSize` 1000 → **65** (`-c`), `kmerSize` 21 → **20** (`-l`) (README rule 2: default if the reference does so). `kmerSize` was already the minimum MUM length passed to the suffix-tree MUM finder (checked by `FindSyntenicBlocks_KmerSizeIsTheMinimumMumLength`: a 30-bp exact match is a MUM for l 29/30, not 31). **Breaking default flip** (callers relying on 1000/21 pass them explicitly). `CompareAssemblies` `kmerSize` 21 **kept**: Mash `Command.cpp` default k = 21 (range 1..32; the library does not impose the upper 32 limit).

### A13-7
MCP title "Assembly — Syntenic blocks (k-mer based)" → "Assembly — Syntenic blocks (nucmer MUM clusters)"; tool description, `find_syntenic_blocks_assemblies.md` / `.mcp.json` (defaults, mapping, pooled-reference rule) and the Chromosome MCP README row updated.

### A12-7 (binaries)
Not built, not run (sandbox refusal stands). Hand-off package: `docs/Validation/review-2026-09/R1-WP13-binaries-handoff.md` (superseded by `docs/Validation/review-2026-09/B10-binaries-handoff.md`, one container for all binaries) + `tools/review/oracles/B10/binaries_handoff_compare.py` (mgaps and TRF 4.10 generators, run and compare steps). **TRF / `mgaps` parity rests on the literal ports (and the independent oracles above) until that package is executed.**

### Oracle numbers
`compare_oracle.py` updated (pooled MUMs, cut per record, `Simple_Adj` coordinates). The 12 locked `OracleCases` fixtures regenerate unchanged (none has a cross-record repeat); new hand/oracle values: refs `A` + `A` vs query `A` → no block (pooled uniqueness; per-record index: 2 blocks); refs `A[0..50)`, `B[0..50)` vs query `A[0..50)+B[0..50)` → `r0 [0,49]/[0,49]`, `r1 [0,49]/[50,99]` (cluster sum 100 ≥ 65, cut per record; each run 50 < 65); with 150 unrelated bases between the two query parts → none; 30-bp match with l 29/30/31 → block/block/none; 150-bp default blocks of `A+RC(B)+C+D` → 3 blocks (old default 1000 → none). C# targeted tier: 415 tests green (`GenomeAssemblyAnalyzer|AssemblyCompare|Synten`, no Fuzzing/Properties/Metamorphic), MCP Chromosome 105, Assembly Fuzzing/Properties/Metamorphic 235.


## R1-WP26 (A14-1, 2026-12-04): QUAST reference-based evaluation

Sources opened (raw.githubusercontent.com/ablab/quast/master, neutral User-Agent): `quast_libs/ca_utils/analyze_contigs.py`, `analyze_misassemblies.py`, `best_set_selection.py`, `misc.py`, `save_results.py`, `quast_libs/contigs_analyzer.py`, `aligned_stats.py`, `N50.py`, `fastaparser.py` (`get_genome_stats`), `basic_stats.py`, `qconfig.py` (defaults: extensive 1000, local 200, scaffold gap 10000 [the brief said 1000; the source says 10000], min alignment 65, min identity 95, ambiguity 0.99, `prokaryote` = circular, `BSS_*`), `rootquast.py`. QUAST master aligns with minimap2 (not nucmer); the `Mapping` records are identical, so nucmer-model blocks feed the same analysis.

Port facts: best-set DP over alignments sorted by (end, len2), penalties `extensive = max(50, min(250, round(5 % ctg))) - 1`, `local = max(2, min(25, round(1 % ctg))) - 1`, scaffold 5, overlap 0.5; stage 2 uses CPython `heapq` ordering (C# re-implements sift-down/up to keep tie behaviour); NA50 = `NG50_and_LG50(sorted blocks, assembly length)`, NGA50 against reference length (incl. N); genome size `skip_ns=True`; duplication ratio `(aligned + internal overlap + ambiguous extra) / aligned_ref_bases`.

Oracle `quast_misassembly_oracle.py` (independent port; the downloaded code was only read, never executed): self-test (relocation 5000 > 1000; inversion; translocation; local 300; scaffold gap 100 N; NG50 hand values 40/30/20/10 → N50 30 L50 2, NG50(200) 10, NG50(1000) None) and 220 random cases (seed 7; 300-case seed 1 run for coverage: 118 relocation, 79 translocation, 46 inversion, 56 local, 35 ambiguous, 82 half-unaligned cases) all equal in 21 fields. Hand numbers: ref 4000 circular, blocks 1..1000 / 2501..3500 → wrap distance 500, inconsistency 500 → one local misassembly, NA50 2000; linear → relocation, NA50 1000, NGA50 1000, LGA50 2.

Not ported (documented; **superseded: `--ambiguity-usage none/one/all` and the > 100-alignment heuristic landed in R2-WP5, F301**, see `QuastOptions.AmbiguityUsage`): `--ambiguity-usage none/all`, `-g` SV BED, `--large` mobile-element rule, fragmented/combined reference, > 100-alignment speed-up heuristic (exact search used), CIGAR-based mismatch/indel counts and CIGAR trimming. Identity of nucmer-model blocks is not measurable without extension (A13-3): default 100.


## R1-WP24 (A13-3, A13-4, 2026-12-04): nucmer anchor extension and delta-filter

Sources opened (raw.githubusercontent.com/mummer4/mummer/master, neutral User-Agent; read only, nothing built or run): `include/mummer/postnuc.hh`, `src/tigr/postnuc.cc` (`extendClusters`, `extendBackward`, `extendForward`, `getForwardTargetCluster`, `getReverseTargetAlignment`, `isShadowedCluster`, `parseDelta`, `printDeltaAlignments`), `include/mummer/sw_align.hh`, `src/tigr/sw_align.cc` (`_alignEngine`, `generateDelta`), `include/mummer/sw_alignscore.hh` (NUCLEOTIDE: match +3, mismatch −7, open −10, continue −7, `GOOD_SCORE` 3), `include/mummer/nucmer.hpp` (`Options`: break_len 200, banding 0, do_extend, to_seqend, do_shadows; `FileAligner::thread_align_file` / `append_cluster`), `src/umd/nucmer_cmdline.yaggo`, `src/tigr/delta-filter.cc`, `src/tigr/delta.cc`, `include/mummer/delta.hh` (`DeltaAlignment_t::read` identity = (total − idyc)/total·100, total = |eR − sR| + 1 + #negative deltas; `DeltaGraph_t::flagScore/flagUNIQ/flagQLIS/flagRLIS/flagGLIS/flagMtoM/flag1to1`, `UpdateBest`, `PickBest` with `srand(1)`/`rand()`).

Findings: (1) the engine is an anti-diagonal affine-gap DP with hopeless-node trimming (`high_score − node > 3·breakLen`) and a stop after `breakLen` diagonals without a new best — a heuristic, so a library SW/NW is not "the same model"; it is ported literally (`SwAligner`). (2) Quirks kept: `isShadowedCluster` never examines alignment 0 (loop `Aip != cbegin()`); `getReverseTargetAlignment` scans down to alignment 0; the match score of a node whose predecessor is `min_score` wraps (unchecked int64). (3) delta-filter `-i/-l` alone streams on the float identity, with graph operations the identity is `float(idy/100)·100`; LIS ties pick the group member with glibc `rand()` (reproduced, TYPE_3 generator, `srand(1)`).

Oracle numbers (`nucmer_extend_oracle.py`; independent transcription, the engine / parse_delta / extend flow of one cluster and the delta-filter graph logic): 14 planted single-cluster cases (5 % substitutions, up to 3 % indels, 0-40 bp flanks; seed 7) — C# `NucmerAlign` (`--mum`) equals coordinates, errors, similarity errors, non-alphas, delta and total in all; 24 delta-filter cases (seed 11; options -i, -l, -q, -r, -q -r, -u 50, -q -o 30, -i -l -q, -q -e 5) equal the kept index list including output order; libc `rand()` first value for `srand(1)` 1804289383 (ctypes). Biopython 1.88 `PairwiseAligner` (global, match 3, mismatch −7, open −10, extend −7): 200 random pairs of 30-120 bp (5 % subst, 3 % indel) — the score of the engine's forced alignment path equals the Biopython optimum in 200/200. Hand values: single substitution at base 300 of 600 → 1 error, delta empty, identity 599/600·100 = 99.8333; 3-bp query deletion → three positive deltas, 3 errors; query = RC(reference) → `(1,400,400,1)`, identity 100.

Not ported / differences: `--maxmatch` anchors, `--forward/--reverse`, SAM output, `promer`; non-ACGT never seeds anchors (nucmer 4 randomises reference `n`); `std::sort` order of fully equal LIS keys (unstable in C++) = input order. The nucmer / delta-filter binaries were not built (campaign rule); parity rests on the literal port and the independent oracle.

## R1-WP25 (A13-5, A13-6, 2026-12-04): dnadiff statistics and Mash sketch comparison

Sources opened (raw.githubusercontent.com, neutral User-Agent; read only, nothing built or run): mummer4/mummer `scripts/dnadiff.pl` (`MakeReport`: report fields, `$SNPBuff` 20, `delta-filter -1` / `-m`, `show-snps -rlTHC`, `show-coords -rclTH`, `show-diff -r/-q`), `src/tigr/show-coords.cc` (`parseDelta`: idy capped 99.99, `%.2f`), `show-snps.cc` (`FindSNPs`, `CheckSNPs`, `PrintTabular`), `show-diff.cc` (`PrintDiff`, `PrintBrk/Gap/Dup/LisJmp/Inv/SeqJmp`), `tigrinc.cc` (`CompareIUPAC`, `Complement`, `Read_String`: lower-casing, non-letters -> x), `delta.cc` (`flagMtoM`, `clean`). Mash side: the existing, already-audited `KmerAnalyzer` sketch pipeline (marbl/Mash `Sketch.cpp`, `hash.cpp`, `CommandDistance.cpp`); no new hash port was written.

Findings: (1) dnadiff `AlignedBases` is not a coverage sum: `dnadiff.pl` starts from the full length of every record with an M-to-M alignment and subtracts each positive show-diff length except DUP (BRK, GAP, JMP, INV, SEQ). (2) `AvgIdentity` uses the identity as printed by `show-coords` (two decimals, 99.99 cap), so it differs from the exact weighted identity in the 3rd-4th decimal. (3) `dnadiff.pl` computes the query AlignedSeqs percent with the reference total (`$rnSeqs ? $qnASeqs / $qnSeqs`): guard and denominator are the reference's, a perl typo not copied (the typed report carries counts and the percent of its own side). (4) show-snps `-C` drops SNPs whose reference or query position is covered by more than one 1-to-1 alignment; IUPAC-compatible differences and N/X are not SNPs; "good" means buffer >= 20 where buffer = 1 + min distance to the alignment ends, bounded by the distances to the neighbouring variants.

Oracle numbers: `dnadiff_oracle.py` = independent Python transcription of the five programs over the delta TEXT produced by `FormatDelta` and the FASTA records (RLIS/QLIS cover flags are taken from the delta-filter port verified in WP24). 13 random cases (3-8 kb, SNP 0.2-0.6 %, indels 0.1-0.4 %, inversion, relocation, tandem duplication, distant query duplication, 300-bp unique insertion, translocation across two reference records, reverse-complemented and unaligned records; seeds 0-12; rows contain 8 INV, 15 JMP, 6 SEQ, 8 GAP, 3 DUP, 2 BRK): every report field, delta text, cover flag and show-diff row equal (first run: only a null-vs-empty string formatting difference in the test, no value mismatch). Run results: targeted tier 1334/1334 passed, Mcp.Chromosome.Tests 137/137. MinHash: `minhash_assembly_oracle.py` with pip `mmh3` 5.3.2 (hash128 = MurmurHash3_x64_128): 24 cases equal (e.g. k 21 s 1000 seed 42: shared 961/1000, J 0.961, D 0.00100 for identical-plus-different-contigs; k 21 s 1000, 1 % divergence: shared 690/1000, D 0.0096); the C# code agrees on all 24 cases and 8 vectors; 8 hash vectors (empty seed 0 -> 0,0; empty seed 42 -> 17305828677633410339, 15060430851467758521; 'a' seed 42 -> 2892890568104748720, 2732500323686427413; ...) equal `KmerAnalyzer.MurmurHash3X64_128`.

Not ported / differences: `std::sort` instability of show-diff ties (input order); SEQ partner order across records (ordinal ids; C++ uses node addresses); the `dnadiff` binary was not built (policy), so the oracle is a transcription, not the binary; `promer`/`-p` prefix files and the `.report` text layout are not produced (typed report instead; `FormatDelta` provides the delta text).



## R2-WP2 addendum (2026-12-04)

Duplication sweep F270-F274: see the R2-WP2 addendum in `ASSEMBLY-DBG-001-Evidence.md` (scipy reference numbers for `StatisticsHelper.LogGamma/Erfc/RegularizedGammaP/Q/GammaDensity`, canonical k-mer / span k-mer helpers, ASCII folds, shared IUPAC helpers). Touches this unit: AnchorExtension `Complement`, Dnadiff complement/IUPAC mask/ASCII folds, `BlastStatistics.ErfC`.


## R2-WP5 addendum (2026-12-04)

QUAST `--ambiguity-usage none/one/all` and the > 100-alignment speed-up: see the "R2-WP5 addendum: QUAST --ambiguity-usage" section of `ASSEMBLY-COMPLETE-001-Evidence.md` (sources opened, 108 oracle cases, reference numbers). Removed from the limitation text of `Assembly_Comparison.md`.

## R3-WP3 addendum (2026-12-04): QUAST `extend` default (A20-4)

Source opened: ablab/quast tag `quast_4.6.3` `quast_libs/ca_utils/align_contigs.py` lines 75-89: `nucmer -c <min_cluster> -l <min_cluster> --maxmatch ...` (no `--noextend`, so extension is on) followed by `delta-filter -i <min_IDY> -l <min_alignment>` (line 199): every QUAST <= 4.x block carries its real delta-alignment identity, which is what makes `--min-identity 95` effective. QUAST >= 5 (tag `quast_5.0.2`, master) replaced nucmer by minimap2 (`run_minimap`), again with real per-alignment identity (CIGAR/`cs` tag); no QUAST version uses identity-100 MUM clusters, so the extended nucmer alignment is the closest reference behaviour (identity-100 blocks are the library's non-QUAST `--noextend` mode). `FindReferenceAlignments` / `AnalyzeAssemblyAgainstReference` / MCP `evaluate_assembly_reference` now default to `extend: true` (full `NucmerAlign` pipeline); `extend: false` is the explicit `--noextend` mode (MUM-cluster blocks, identity 100). The QUAST oracle corpora (`quast_misassembly_oracle.py`) feed supplied alignments to `AnalyzeReferenceAlignments` and are unaffected.

## R3-WP4b addendum (2026-12-04): nucmer --forward / --reverse (A20-15a, F381)
Sources opened (raw.githubusercontent.com/mummer4/mummer/master, neutral User-Agent): `src/umd/nucmer_cmdline.yaggo` (`-f/--forward` "Use only the forward strand of the Query sequences"; `-r/--reverse` "Use only the reverse complement of the Query sequences", `off; conflict "forward"`), `src/umd/nucmer_main.cc` lines 87-88 (`if(args.forward_flag) opts.forward(); if(args.reverse_flag) opts.reverse();`), `include/mummer/nucmer.hpp` (`enum ori_type { FORWARD = 1, REVERSE = 2, BOTH = 3 }`, `forward()` / `reverse()` set `orientation`), `src/umd/nucmer.cc` (`if(options.orientation & FORWARD)` clusters the forward matches, `if(options.orientation & REVERSE)` the matches of the reverse-complemented query). Implementation: the strand loop of `FindNucmerClusters` skips the other strand. Oracle `nucmer_strand_oracle.py` (brute-force MUMs + the independent single-cluster extension transcription, query = forward part + reverse-complemented part; 12 rows; -r record = extension on rc(query) mapped back with sQ = |Q| - sB + 1): C# equals Python on 12/12 for coordinates, errors, similarity errors and delta. Binaries not built (campaign rule).

## R4-WP3 addendum (2026-12-05): dnadiff complement and `find_reference_alignments` (A21-17, A21-21; F491, F493)

`Dnadiff.IupacComplementLower` (tigrinc.cc complement, also used by `AnchorExtension`) now delegates to `SequenceExtensions.GetComplementBase` + `SequenceCase.ToLowerAscii`, keeping `u` unchanged (tigrinc.cc has no `u`; the canonical table maps U to A) and non-IUPAC symbols unchanged. `GenomeAssemblyAnalyzer_NonAsciiFold_R4WP3_Tests` compares it with the old literal table for all 65536 BMP characters (identical); the dnadiff / nucmer oracle tests pass unchanged. MCP `find_reference_alignments` exposes `FindReferenceAlignments` (QUAST 1-based coordinates; a 300-base substring of a random 600-base reference aligns as ref 101..400 / contig 1..300, identity 100; reverse-complement gives contigStart > contigEnd; `extend=false` blocks carry the supplied identity).
