# B10 (Assembly) reference oracles

Python oracles used to cross-check B10 fixes (see docs/Validation/review-2026-09/B10.md and the unit Evidence files).
Run with `python3 -I <file>`.

| File | Unit | Reference transcribed |
|---|---|---|
| `scaffold_oracle.py` | ASSEMBLY-SCAFFOLD-001 | Huson, Reinert & Myers 2002 Alg. 5.1 greedy scaffolding; ABySS overlap collapse; AGP v2.1 gaps |
| `cover_oracle.py` (+ `bowtie2_mapq_ref.cpp`) | ASSEMBLY-COVER-001 | Bowtie 2 end-to-end ungapped placement / score model (`--mp 6,2`, `--np 1`, `--score-min`, `--n-ceil`) → SAM with MAPQ from the verbatim `unique.h` `BowtieMapq2` C++ harness (g++) and QUAL → pysam `samtools depth -a -Q -q` |
| `emboss_merger_port.py` | ASSEMBLY-MERGE-001 | EMBOSS `merger.c` overlap conflict rule |
| `gaps_oracle.py` | ASSEMBLY-GAPS-001 | QUAST `qutils.split_by_ns` (verbatim) + `--min-contig` filter; seqtk `stk_gap`; numpy median |
| `musket_oracle.py` | ASSEMBLY-CORRECT-001 | Musket 1.1 `ParaCorrect` stages 1–3 (defects (a)/(b) corrected, see Evidence) |
| `trim_cutadapt_oracle.py` | ASSEMBLY-TRIM-001 | cutadapt 5.2 `quality_trim_index`: 3'-only default (-q C = (0,C)) vs both ends, 20000 random reads vs the running-sum formulation |
| `correct_default_oracle.py` | ASSEMBLY-CORRECT-001 | `musket_oracle.py` two-sided stage, canonical vs forward-only spectrum (default flip A9-1) |
| `completeness_oracle.py` | ASSEMBLY-COMPLETE-001 | Merqury `kmerHistToPloidyDepth` (filt), `spectra-cn.sh` completeness, `qv.sh` QV; GenomeScope 1.0 `uniroot` error rate + `total_len`; BUSCO `hmmer.py` percentages/notation; compleasm v0.2.6 pass filter + `record_1st_gene_label`; Biopython 1.88 local alignment |
| `wp4_oracle.py` (+ `compare_wp4.py`) | DBG, CORRECT, GAPS, STATS, TRIM, SCAFFOLD (audit round 1, WP4) | Velvet `velvetifySequence`/`writeNucleotide` (non-ACGT -> A) + double-strand graph (BA3M and node-centric constructions), Musket A-encoding, QUAST `correct_seq`/`split_by_ns`/`GC_content`/`au_metric(reference_length)`, BWA `bwa_trim_read` + `BWA_MIN_RDLEN`, scaffold unknown-gap length |
| `repeat_windowmasker_pattern_oracle.py` | ASSEMBLY-REPEAT-001 (R1-WP11) | NCBI `CSeqMaskerWindowPattern`/`PatternAmbig` discontiguous units (+ `DoMask` first pass, merge pass, percentile thresholds via the other WindowMasker oracles); `selfcheck` all-ones = contiguous |
| `scaffold_zipper_oracle.py` | ASSEMBLY-SCAFFOLD-001 (R1-WP15) | Huson 2002 Alg. 5.1 happy/unhappy gain test + Alg. 5.2 interleaving merge (absolute-coordinate paths), §2.3 transitive reduction; `python3 scaffold_zipper_oracle.py gen <seed> <n> <out>` writes cases/expected for a C# harness (run without -I: imports `scaffold_oracle`) |
| `gap_estimator_oracle.py` | ASSEMBLY-SCAFFOLD-001 (R1-WP11) | Huson 2002 §2.1-2.2 mate-edge bundling; GapEst ML (scipy quad+brentq) and BESST/mathstats `param_est.py` transcription |
| `gapped_overlap_oracle.py` (+ `gapped_overlap_harness.cs.txt`) | OLC / MERGE / SCAFFOLD (R1-WP18) | EMBOSS `embAlignPathCalc`/`embAlignWalkNWMatrix`/`merger_Merge` port (EDNAFULL 50/5); ABySS `alignOverlap`/`Backtrack`/`createConsensus` + `mergeContigs` join port; Biopython 1.88 `PairwiseAligner` ends-free scores. `gen <seed> <n> <prefix>` / `sgen` (scaffold) write cases + expected, the harness (console project referencing Seqeron.Genomics.Alignment, as `wp8_harness`) writes `got`, `compare <prefix>` prints the counts |

| `quake_oracle.py` | ASSEMBLY-CORRECT-001 (R1-WP21b, A9-6) | Quake `count-qmers.cpp` CountMers; `cov_model_qmer.r` (est.cov, mixture likelihood, R `optim` BFGS = `vmmin` transcription checked on Rosenbrock vs R's documented result, `cutoff` grid); `correct.cpp`/`Read.cpp`/`edit.cpp` (error regions, `correct_cc`, learned error model, trim, output tags), numpy float32 for C++ `float`. `gen <seed> <n> <out>` / `modelgen <seed> <n> <out>` write the embedded jsonl rows (`TestData/Assembly/quake_*_oracle.jsonl`); `selfcheck` runs the vmmin check |

The DBG (Rosalind BA3M) and consensus (Biopython 1.85 `dumb_consensus`) oracles are embedded in their Evidence files;
the STATS oracle is QUAST `quast_libs/N50.py`, imported unchanged; the TRIM oracle is pip `cutadapt==5.2`
`cutadapt.qualtrim.quality_trim_index`.

| `readpairs_oracle.py` | ASSEMBLY-SCAFFOLD-001 (R1-WP27b, A2-6a) | SSPACE-Basic `bowtie -v -m 1` unique placement (brute-force Hamming, <= 4 substitutions = Bowtie 2 default at L = 40) + duplicate-pair filter + `sspace_links_oracle.run`; `gen <seed> <n> <out.jsonl>` writes `TestData/Assembly/readpairs_links_oracle.jsonl` (run without -I) |
| `multik_oracle.py` | ASSEMBLY-DBG-001 (R1-WP27b, A2-6b) | IDBA-UD `IterateHashGraph`/`InsertIterativeKmers` k-mer-set iteration, node-centric unitigs; `gen <seed> <n> <out.jsonl>` writes `TestData/Assembly/multik_dbg_oracle.jsonl` |
| `besst_estimators_oracle.py` | ASSEMBLY-SCAFFOLD-001 (R2-WP7, A19-16 a/b) | Literal transcriptions of mathstats `param_est.stddev_given_d` and BESST `libmetrics.get_metrics`/`getdistr` (+ scipy `quad` check); `python3 -I besst_estimators_oracle.py <TestData/Assembly dir>` writes `besst_stddev_oracle.jsonl` (240) and `besst_insert_oracle.jsonl` (220) |
| `scaffold_chomp_oracle.py` | ASSEMBLY-SCAFFOLD-001 (R2-WP7, A19-16 c) | ABySS `MergeContigs.cpp` `mergeContigs` with the `chomp(seq, 'n')` retry (imports the `gapped_overlap_oracle.py` ABySS ports); `python3 -I scaffold_chomp_oracle.py out.jsonl` (240 joins) |
| `genomescope_fit_oracle.py <out> topology` | ASSEMBLY-COMPLETE-001 (R2-WP7, A19-19) | GenomeScope 2.0 topology >= 1 fits (8 simulated spectra, scipy bounded trust-region); `genomescope_models_gen.py model_functions.R genomescope_models.py GenomeAssemblyAnalyzer.GenomeScopeModels.cs` regenerates the tables for all (ploidy, topology) |
| `tblastn_xdrop_oracle.py OUT SEED N` | ASSEMBLY-COMPLETE-001 (R3-WP6a, A20-10) | 130 new cases (spliced multi-exon, tandem repeats, divergent homologs) run with real BLAST+ 2.12.0 tblastn (`-sum_stats true/false`, default flags recorded) to validate the X-drop extension pipeline (`TestData/Assembly/tblastn_xdrop_oracle.jsonl`, seed 9061). |
| `tblastn_cbs_oracle2.py OUT SEED N` | ASSEMBLY-COMPLETE-001 (R3-WP12, A20-10) | 160 unbiased / near-identical cases run with real BLAST+ 2.12.0 tblastn `-seg no -comp_based_stats 0..3`; writes `TestData/Assembly/tblastn_cbs_oracle_unbiased.jsonl` (seed 777) |
| `cbs_matrix_oracle.py OUT SEED N` (+ `cbs_tables.json`) | ASSEMBLY-COMPLETE-001 (R3-WP12, A20-10) | Independent numpy/scipy computation of the composition-adjusted scaled BLOSUM62 matrix (Sinkhorn scaling + brentq instead of the C Newton solver; lambda by brentq); writes `TestData/Assembly/cbs_matrix_oracle.jsonl` (seed 5, 48 pairs) |
| `seg_oracle.py OUT SEED N` | ASSEMBLY-COMPLETE-001 (R3-WP12, A20-10) | BLAST+ `segmasker` 2.12.0 (window 10, locut 1.8, hicut 2.1) masks of 150 random / biased / low-complexity proteins; writes `TestData/Assembly/seg_oracle.jsonl` (seed 11) |
