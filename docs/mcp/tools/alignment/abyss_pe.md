# abyss_pe

The abyss-pe pipeline of ABySS 2.3.7 for paired-end libraries, mate-pair libraries (mp=), single-end reads only (se=: reads1 and reads2 empty; the default goals are then unitigs and stats, and goal names the others) and long sequences (long=), with the single-process ABYSS, with np1 mpirun -np 1 ABYSS-P, or with bloomSize (B=) abyss-bloom-dbg and abyss-rresolver-short: ABYSS (FASTQ reads are trimmed with q), AdjList, abyss-filtergraph, MergeContigs, PopBubbles (unitigs), abyss-map, abyss-fixmate, DistanceEst, abyss-todot, Overlap, SimpleGraph, MergePaths, PathOverlap, PathConsensus (contigs), abyss-scaffold (scaffolds), bwa mem and abyss-longseqdist (long scaffolds), abyss-fac and the .md/.html statistics. reads1/reads2 are the first paired-end library; libraries adds further ones. Returns unitigs, contigs, scaffolds, the scaffold graph, the stats table and, with longLibraries, long scaffolds; allFiles also returns every output file. K= without bloomSize assembles with the paired de Bruijn graph (abyss-paired-dbg, abyss-filtergraph --assemble). aligner=kaligner (KAligner, ParseAligns), bwamem, bwa, bowtie or bowtie2 replace abyss-map (aligner=dida is not offered); db=true returns the counters of the SQLite database (11 tables); cs=1 replaces PathConsensus by KAligner and Consensus (use contigsOnly: real abyss-pe cs=1 stops at scaffolding when Consensus writes contigs out of id order). scaftigs=true adds the goal scaftigs (abyss-fatoagp), sealScaffolds the goal seal-scaffolds (abyss-sealer on the scaffolds with the paired-end and single-end reads). Output files were compared byte for byte with real abyss-pe on generated runs; stageOptions are the *_OPTIONS variables, typed per stage. Where real abyss-pe stops with an error (empty histogram, forward-forward library, range N for a mate-pair library, no contigs) the tool fails. Intended for small genomes (the k-mer table, the FM-index and all files are held in memory).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_pe` |
| **Method ID** | `SequenceAssembler.AbyssPeWithLibraries` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Composes the ports of every `abyss-pe` stage (`abyss-pe name=N k=K lib='pe1 pe2' pe1=... [mp=mp1 mp1=...] [long=rna rna=...] [se=S] [np=1] [K=half] [B=bytes [H=h] [x=seed]] [aligner=map|map-ssq|kaligner|bwamem|bwa|bowtie|bowtie2|bwasw] [cs=1] [db=FILE] scaffolds scaffolds-graph [long-scaffs] stats`, or, with `se=` and no `lib`, `unitigs stats`; see Goals). `np1` reproduces `mpirun -np 1 ABYSS-P`; larger `np` is not offered because `ABYSS-P` output then differs between runs on the same input (6 distinct outputs in 12 runs with `-np 2`). `v=-v` changes only stderr and the `@PG` line of the `.sam.gz` alignments, which the tool does not return.

Verification against apt abyss 2.3.7: output files of 184 single-library runs, 120 runs with several libraries / mate pairs / FASTQ and 100 `long=` runs equal the real ones byte for byte, and real failures fail; the `ABYSS-P -np 1` assembler equals the binary on 400 libraries (contigs, bubbles, histogram).

`B=` runs `abyss-bloom-dbg -j1` and `abyss-rresolver-short -j1 -f0.8` (all their output files, histograms included, are returned with `allFiles`). With `cs=1` use `contigsOnly`: `Consensus` writes the contigs in hash order and real `DistanceEst` then stops during scaffolding. Against apt abyss 2.3.7: 150 `B=` runs (121 equal, 29 failing in both), 40 `cs=1` runs, 40 `aligner=kaligner` runs and 24 `aligner=bwamem` runs without a difference (`abyss_r28a_real_oracle.py`).

`K=` without `B` runs `abyss-paired-dbg` (without `np`, as real `abyss-pe` does when the goals are named) or, with `np1`, `abyss-paired-dbg-mpi` and `AdjList -K`. `aligner=bwa` is `bwa aln` + `bwa samse`; `aligner=bowtie2` is `bowtie2 --local` (the command the wrapper means: as shipped it fails with Bowtie 2 2.5) and needs FASTQ reads; `aligner=bwasw` is `bwa bwasw`; its wrapper drops every second read, so the run fails unless discarded unchaste reads shift the interleaving (compared with the real pipeline: `abyss_bwasw_real_oracle.py`); `map-ssq` gives the files of `map`. Comparisons with the real binaries: `abyss_r29a_real_oracle.py`. `B=` is reproducible only with `j=1` (real `abyss-bloom-dbg -j4` writes a different contig order on every run).

`aligner=bowtie` is `bowtie -S` of Bowtie 1.3.1 (`-n 2` seeded search; FASTQ reads). `db=true` returns the counter columns of the SQLite database (`database`: table and counters per tool run, 11 tables; no run id, time, path, command line or library names); like the real pipeline it fails with `aligner=kaligner|bwa|bwamem|bwasw|bowtie|bowtie2` and when `DistanceEst` sees a single contig. Comparisons with the real binaries (every table row, every output file): `abyss_bowtie_db_real_oracle.py`.

`scaftigs=true` is the goal `scaftigs` ([abyss_fatoagp](abyss_fatoagp.md) with `FATOAGP_OPTIONS` from `scaftigsMinScaffoldLength` / `scaftigsMinLength`; files `-scaffolds-agp.fa`, `-scaffolds.agp`, `-scaftigs.fa`, `-scaftigs.agp`). `sealScaffolds` is the goal `seal-scaffolds` ([abyss_sealer](abyss_sealer.md) on the scaffolds with the reads of the paired-end libraries and `se`, `sealer_ks` default 90..30; files `-scaffolds-sealed.fa` and `-8_*`); as in `abyss-pe`, no Bloom filter size is passed, so `bloomSize` must be given. Compared with real `abyss-pe ... scaftigs seal-scaffolds` on 100 libraries (`abyss_goals_real_oracle.py`).

Not ported: `aligner=dida` (no DIDA binary: `dida-wrapper` is not installed and not in the apt sources), `lr=` (needs the external tigmint and arcs programs), and the goals that only call external programs (`bam`, `mp-bam`, alignment to a reference).

### Goals and single-end reads

`se=` without `lib` is `reads1: []`, `reads2: []` with `singleReads` (also with mate-pair `libraries`). Without a named goal `abyss-pe` then builds the unitigs and their statistics; with `longLibraries` the statistics need `long-scaffs`, so every level is built. `goal` names the others: `unitigs` (`unitigs unitigs-graph`, no statistics), `contigs` (as `contigsOnly`) and `scaffolds` (`scaffolds scaffolds-graph stats`; contigs, scaffolds, scaftigs, seal-scaffolds and long-scaffs all work from single-end reads). The `stats` table has a contigs row only with paired-end input and a scaffolds row only with paired-end or mate-pair input.

### Stage options (`stageOptions`)

The `abyss-pe` make file appends each `*_OPTIONS` variable after its own arguments, so a value replaces the one a pipeline parameter would set (`DISTANCEEST_OPTIONS` stands before `-l -s -n`). Null fields keep the pipeline's value.

| Key (variable) | Fields (program option) |
|----------------|-------------------------|
| `abyss` (`ABYSS_OPTIONS`) | `chastity` (`--no-chastity`), `trimMasked` (`--no-trim-masked`) |
| `rResolver` (`RRESOLVER_OPTIONS`) | `threshold` -t, `extract` -x, `minTests` -m, `maxTests` -M, `branching` -n, `maxReadSize` -R, `bloomFactor` -f, `rValues` -r, `approxFactors` -a |
| `filterGraph` (`FILTERGRAPH_OPTIONS`) | `minCoverage` -c, `maxCoverage` -C, `minLength` -l, `maxLength` -L, `minOverlap` -m, `islandLength` -T, `tipLength` -t, `shim`, `shimMaxDegree`, `assemble` |
| `popBubbles` (`POPBUBBLES_OPTIONS`) | `maxBranches` -a, `bubbleLength` -b, `identity` -p, `minCoverage` -c, `scaffold` |
| `map` (`MAP_OPTIONS`, `ALIGNER_OPTIONS`; `abyss-map` only) | `minAlign` -l |
| `fixMate` (`FIXMATE_OPTIONS`) | `minAlign` -l, `printAll` --all |
| `distanceEst` (`DISTANCEEST_OPTIONS`), `scaffoldDistanceEst` (`SCAFFOLD_DE_OPTIONS`), `libraries[].distanceEst` (`NAME_de`) | `minMapQuality` -q, `minDistance` --mind, `maxDistance` --maxd, `reverseForward` --rf/--fr, `method` (`MaximumLikelihood`, `Median`, `Mean`) |
| `overlap` (`OVERLAP_OPTIONS`) | `minOverlap` -m, `scaffold`, `maskRepeat` |
| `simpleGraph` (`SIMPLEGRAPH_OPTIONS`) | `minPairs` -n, `seedLength` -s, `distanceError` -d, `scaffold`, `extend` (`--max-cost` is `simpleGraphMaxCost`) |
| `mergePaths` (`MERGEPATHS_OPTIONS`) | `seedLength` -s, `genomeSize` -G, `greedy` |
| `pathConsensus` (`PATHCONSENSUS_OPTIONS`) | `distanceError` -d, `branches` -a, `identity` -p |
| `scaffold` (`SCAFFOLD_OPTIONS`) | `n` -n, `s` -s (number or range), `minGap`, `maxGap`, `complex`, `lineSearch` --line |
| `longSeqDist` (`LONGSEQDIST_OPTIONS`) | `minGap` --min-gap |
| `fac` (`FAC_OPTIONS`) | `minLength` -t, `genomeSize` -G, `countAmbiguous`, `trimMasked` |

`FATOAGP_OPTIONS` and `SEALER_OPTIONS` are `scaftigsMin*` and `sealScaffolds`; `SCAFFOLD_DE_S` / `SCAFFOLD_DE_N` are `scaffoldDeS` / `scaffoldDeN`.

Not offered, because the port of the stage does not implement it or it only writes a further file or diagnostics: `ABYSS`/`abyss-bloom-dbg` `--mask-cov`, `-i` (load a Bloom filter), `-g`, `--cov-track`, `--read-log`, `--ref`, `--trace-file`, `--checkpoint*`, `--qr-seed`; `abyss-rresolver-short` `-e`, `-S`, `-U`, `-q` (unused by the binary); `abyss-filtergraph` `-i`, `-r`; `PopBubbles --bubble-graph` (replaces the path output the next stage reads); `MergePaths -g`; `abyss-map` `-C`, `-s`, `-d`, `--order`, `--multi`, `--no-rc`, alphabets, `--chastity`; options of the other aligners; `abyss-fixmate` `--qname` (changes only the `.sam.gz`), `--diff`, `-s`, `-c`; `abyss-fac` `-d`, `-j`, `-m` (another table format than the one `abyss-tabtomd` and `pandoc` read); `PathConsensus -D -M -P`; `-v` and `-j`; `LR_*`, `DIDA_*`, `BWASW_OPTIONS`, `SAMTOBREAK_OPTIONS` (goals that are not ported).

Comparisons with the real pipeline (`abyss_pe_goals_options_real_oracle.py`): 4000 runs with random goals, single-end-only and mate-pair inputs and options, and 3000 runs with one option each, without a difference in any file or exit status. `fac.trimMasked`, `filterGraph.assemble`, `filterGraph.shim`, `mergePaths.genomeSize`, `mergePaths.greedy`, `overlap.maskRepeat`, `overlap.scaffold`, `pathConsensus.distanceError`, `rResolver.bloomFactor`, `scaffold.complex`, `scaffold.lineSearch`, `scaffold.maxGap` and `scaffoldDistanceEst.maxDistance` changed no file of the real pipeline on those inputs.

A `B=` run on a saturated Bloom filter can take very long (so does the real `abyss-bloom-dbg`, which with the default stack dies of stack overflow); the search stops with an error if one branch path exceeds 2^21 k-mers.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPe.cs#L396](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPe.cs#L396)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (sections 5.16-5.20)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads1` | array | Yes | Read 1 of every pair (FASTA sequences); empty with single-end reads only. |
| `reads2` | array | Yes | Read 2 of every pair, same order. |
| `k` | integer | Yes | k: the k-mer size (5-192). |
| `singleReads` | array | No | se: unpaired reads, used by the k-mer assembly only; with empty `reads1`/`reads2` the whole input. |
| `s` | integer | No | s: minimum seed contig length (default 1000). |
| `n` | integer | No | n: minimum number of pairs (default 10). |
| `l` | integer | No | l: minimum alignment length (default 40). |
| `scaffoldS` | string | No | S: scaffolding seed length or range min-max (default 100-5000). |
| `scaffoldN` | string | No | N: scaffolding number of pairs or range (default 15-20). |
| `graph` | string | No | graph: adj, dot (default), gfa1 or gfa2. |
| `m` | integer | No | m: minimum AdjList overlap (default k-1 for k <= 50, else 50). |
| `p` | number | No | p: minimum identity of bubble branches (default 0.9). |
| `a` | integer | No | a: maximum branches of a bubble (default: the binaries' 2 / 4). |
| `b` | integer | No | b: bubble length of ABYSS and PopBubbles (default 3k / 10000). |
| `d` | integer | No | d: SimpleGraph distance error (default 6). |
| `genomeSize` | integer | No | G: expected genome size for statistics and scaffolding (0 = not given). |
| `strandSpecific` | boolean | No | ss=1: strand-specific library. |
| `erode` | integer | No | e: ABYSS erosion coverage (default from the k-mer histogram). |
| `erodeStrand` | integer | No | E: ABYSS per-strand erosion coverage. |
| `trimLength` | integer | No | t: ABYSS tip length (default k). |
| `coverage` | integer | No | c: ABYSS minimum contig k-mer coverage. |
| `kmerCoverage` | integer | No | kc: ABYSS minimum k-mer multiplicity. |
| `name` | string | No | name: prefix of the output files (default abyss). |
| `allFiles` | boolean | No | Also return every file the pipeline writes. |
| `quality1` | array | No | FASTQ quality strings of reads1 (omit for FASTA). |
| `quality2` | array | No | FASTQ quality strings of reads2. |
| `trimQuality` | integer | No | q: quality threshold for trimming the ends of FASTQ reads before the assembly (default 3). |
| `maskQuality` | integer | No | Q: mask FASTQ bases below this quality as N in the assembly reads (0 = off). |
| `illuminaQuality` | boolean | No | The quality offset is 64 (ABYSS_OPTIONS=--illumina-quality). |
| `libraries` | array | No | Further libraries: name, reads1, reads2, quality1, quality2, pairedEnd (in lib), matePair (in mp), s, n, l, distanceEst. A mate-pair library needs a single number scaffoldN or scaffoldDeN. |
| `longLibraries` | array | No | long= libraries (name, sequences): long reads or transcripts used to join the scaffolds. |
| `matePairL` | integer | No | L: minimum alignment length of mate-pair-only libraries (default l). |
| `np1` | boolean | No | np=1: assemble unitigs as mpirun -np 1 ABYSS-P does. |
| `bloomSize` | string | No | B: Bloom filter size such as 100M (k, M, G = powers of 1024). Switches to abyss-bloom-dbg and abyss-rresolver-short; e, E and c are then not accepted. |
| `bloomHashes` | integer | No | H: hash functions of abyss-bloom-dbg (with bloomSize, default 4). |
| `spacedSeed` | string | No | x: spaced seed of abyss-bloom-dbg (with bloomSize), a symmetric 0/1 string of length k. |
| `singleKmer` | integer | No | K: with bloomSize the half length of a paired spaced seed of abyss-bloom-dbg; without it the paired de Bruijn assembler abyss-paired-dbg (np1: abyss-paired-dbg-mpi and AdjList -K) with pairs of K-mers spanning k >= 2K bases. |
| `aligner` | string | No | aligner: map (default), map-ssq, kaligner, bwamem, bwa (bwa aln / samse), bowtie (bowtie -S, Bowtie 1 -n 2 mode; FASTQ reads), bowtie2 (bowtie2 --local; FASTQ reads) or bwasw (bwa bwasw; the wrapper normally drops every second read, so the run fails as the real one does); ss=1 always uses map. |
| `cs` | boolean | No | cs=1: contigs are the Consensus of KAligner alignments instead of PathConsensus. |
| `contigsOnly` | boolean | No | Stop after the goals contigs contigs-graph (no scaffolds and statistics). |
| `db` | boolean | No | db=: also return the counters each tool writes to the SQLite database (without run id, time, path, command line and library names), in execution order. Fails, as the real pipeline does, with aligner=kaligner, bwa, bwamem, bwasw, bowtie or bowtie2 and when DistanceEst has a single contig. |
| `xtip` | boolean | No | xtip=1: abyss-filtergraph -t 2k removes tips shorter than 2k. (default: false) |
| `simpleGraphMaxCost` | integer | No | SIMPLEGRAPH_OPTIONS=--max-cost=: search limit of SimpleGraph (0 to 4294967295; default 100000). |
| `scaftigs` | boolean | No | Goal scaftigs: also return the scaftigs and their AGP. |
| `scaftigsMinScaffoldLength` | integer | No | FATOAGP_OPTIONS -s (default 200). |
| `scaftigsMinLength` | integer | No | FATOAGP_OPTIONS -S (default 50). |
| `sealScaffolds` | object | No | Goal seal-scaffolds: bloomSize (required), kmerSizes (default 90,80,70,60,50,40,30), flankLength, maxGapLength, maxPaths, maxCost, maxBranches, maxMismatches, maxFlankMismatches, fixErrors, mask, trimQuality. |
| `goal` | string | No | Goals: default (scaffolds and stats; single-end reads only: unitigs and stats), unitigs (unitigs unitigs-graph), contigs (contigs contigs-graph, as contigsOnly) or scaffolds (scaffolds and stats, also for single-end reads only). scaffoldGraph holds the graph of the last level built. |
| `stageOptions` | object | No | The *_OPTIONS variables; see Stage options. |
| `scaffoldDeS` | integer | No | SCAFFOLD_DE_S: minimum seed length of DistanceEst for mate-pair-only libraries (default: the start of scaffoldS). |
| `scaffoldDeN` | integer | No | SCAFFOLD_DE_N: minimum number of pairs of DistanceEst for mate-pair-only libraries (default scaffoldN). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `unitigs` | string | name-unitigs.fa |
| `contigs` | string | name-contigs.fa |
| `scaffolds` | string | name-scaffolds.fa |
| `scaffoldGraph` | string | name-scaffolds graph (the contig or unitig graph when the run stops earlier) |
| `stats` | string | name-stats.tab (abyss-fac) |
| `files` | array | Every file (name, content) with allFiles |
| `longScaffolds` | string | name-long-scaffs.fa (with longLibraries, else null) |
| `database` | array | With db: one {table, counters} per tool run (the columns of the SQLite row), else null |
| `scaftigs` | string | name-scaftigs.fa (with scaftigs, else null) |
| `scaftigsAgp` | string | name-scaftigs.agp (with scaftigs, else null) |
| `sealedScaffolds` | string | name-scaffolds-sealed.fa (with sealScaffolds, else null) |

## Example

### Single-end reads only, with FAC_OPTIONS=-t0

```json
{"reads1":[],"reads2":[],"k":21,"singleReads":["CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGT","CCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGC","TAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAAT","TTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAG","ACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGG","TGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAAC","CGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCT","CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGT","CCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGC","TAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAAT","TTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAG","ACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGG","TGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAAC","CGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCT"],"bloomSize":"100k","name":"x","stageOptions":{"fac":{"minLength":0}}}
```

**Response:**

```json
{"unitigs": ">0 90 280 read:s1\nCCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCT\n", "contigs": "", "scaffolds": "", "scaffoldGraph": "digraph adj {\ngraph [k=21]\nedge [d=-20]\n\"0+\" [l=90 C=280]\n\"0-\" [l=90 C=280]\n}\n", "stats": "n\tn:0\tL50\tmin\tN75\tN50\tN25\tE-size\tmax\tsum\tname\n1\t1\t1\t90\t90\t90\t90\t90\t90\t90\tx-unitigs.fa\n"}
```

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option or an input the real binary aborts on |

## Change History

- **R25a (F2300-F2306)**: new tool.
- **R27c (F2580-F2585)**: several libraries, mate pairs, FASTQ trimming, long sequences, np=1, .md/.html statistics.
- **R28a (F2620-F2627)**: `B=`, `cs=`, `aligner=kaligner|bwamem`, contigs-only goal.
- **R31a (F2740-F2743)**: `aligner=bowtie` and `db=` (the counters of the SQLite database).
- **B10 P35**: goals `scaftigs` and `seal-scaffolds`.
- **B10 P40**: single-end reads only, `goal`, `stageOptions` (the `*_OPTIONS` variables), `scaffoldDeS`/`scaffoldDeN`, `libraries[].distanceEst`; no stack overflow on a saturated Bloom filter.
