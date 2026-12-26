---
type: concept
title: "Repeat library annotation (user-supplied Dfam / RepeatMasker library)"
tags: [annotation, algorithm, repeats]
mcp_tools:
  - annotate_repeats_with_library
sources:
  - docs/algorithms/Annotation/Repeat_Library_Annotation.md
  - docs/Evidence/ANNOT-REPEATLIB-001-Evidence.md
  - tests/TestSpecs/ANNOT-REPEATLIB-001.md
  - docs/Validation/review-2026-09/B11.md
source_commit: 0e9784b971a9906244d67748d1e24b1e56eea651
created: 2026-12-21
updated: 2026-12-21
---

# Repeat library annotation (user-supplied Dfam / RepeatMasker library)

`RepeatLibrary.Load(path)` reads a locally downloaded `Dfam-RepeatMasker.lib` (`>name#Class/Family @species [S:..]`) or Dfam EMBL file (`ID/NM/AC/KW/OS/SQ`), optionally gzip; `RepeatLibraryAnnotator.AnnotateRepeats` scans a DNA sequence against every consensus on both strands (k-mer seeds -> canonical affine-gap Smith-Waterman-Gotoh -> cross_match `-masklevel` overlap resolution) and returns family, class, start, end, strand, score, percent identity and consensus coordinates. MCP: `annotate_repeats_with_library`.

- **Dfam is not embedded** (owner decision 2026-12-21): CC0 1.0 but 16 MB to 4.5 GB; the caller passes the path, nothing is downloaded by library code.
- Defaults follow RepeatMasker's general search recipe (match 9, mismatch -12, gap -25 - 5k, cutoff 225, band 14, masklevel 80) without its GC-dependent matrices: a documented analogue, **not** RepeatMasker (equivalence not claimed; measured against real RepeatMasker 4.1.9 in F73, see below).
- Measured (full 26,292-consensus library): planted benchmark precision 99.5 %, recall 73-76/90 vs blastn 83/90 and Smith-Waterman-detectable 89/90 (misses at 25-30 % divergence), 1-bp median boundary error; 100 kb BRCA1 locus vs Ensembl soft-mask: precision 99.0 %, recall 82.8 % (blastn 97.9 % / 85.7 %).
- **Against real RepeatMasker 4.1.9 (F73, 2026-12-22, same library and benchmarks, `-nolow`):** planted copies recall 88/90 (both seeds) vs 73/90 and 76/90, the gap all at >= 20-30 % divergence; Seqeron masks 83-84 % of RepeatMasker's bases at 99.2-99.9 % precision (BRCA1 100 kb: 45,794 of 54,347 bp), median boundary difference 0 bp, class/family label agrees on 99-100 % of shared bases (planted) / 83.9 % (real DNA, fragmentary RepeatMasker hits). Precise and label-faithful, less sensitive, not equivalent. A Docker oracle for re-running it is in `tools/repeatmasker-oracle/` (F74, 2026-12-23: both targets built and run, F73 numbers reproduced; RepeatMasker `-s` 90/90, `-q` 86/90 vs default 88/90 planted recall, default simple-repeat masking moves the comparison by 0.1 point, `-lib` and `-species` cannot be combined; F75, 2026-12-23: `run.sh fetch-dfam <partition|taxon> <cache-dir>` downloads FamDB partitions on demand into a mounted cache (never into the image; resumable, md5-checked, `--yes` above 1 GB) and `compare.py --species` compares RepeatMasker's FamDB family set with Seqeron's 26,292-consensus library (different family sets, family-level differences expected); validated on partition 16 and the Docker mount, but the `-species human` run did not fit in F75's sandbox: partition 7 unpacks to 60.3 GB, not the 36 GiB first estimated; F77 (2026-12-26): `-species human` run on partition 7 (60.3 GB unpacked; downloaded, run, deleted): BRCA1 100 kb, Seqeron masks 85.2 % of RepeatMasker-species-human's 51,929 bp at 96.6 % precision (84.4 % / 96.6 % with `-s`), best-hit class/family label agrees on 98.8 % of shared bases, family name on 27.7 %; RepeatMasker-species-human vs Ensembl soft-mask 94.1 % recall / 99.2 % precision (Seqeron 82.8 % / 99.0 %); planted benchmark: RepeatMasker finds only 14/90 and 11/90 copies (they come from the all-taxa library), so Seqeron's precision against it (15.2 % / 10.8 %) is a family-set effect, not a sensitivity measure. The two tools use different family sets; no sourced defect, nothing tuned); RepeatMasker output tables are committed under `docs/Evidence/ANNOT-REPEATLIB-001/repeatmasker/`.
- Related: [[repetitive-element-detection]] (tandem / inverted repeats, `ClassifyRepeat`).
