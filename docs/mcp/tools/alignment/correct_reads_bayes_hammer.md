# correct_reads_bayes_hammer

SPAdes BayesHammer read error correction: quality-aware k-mer statistics, Hamming-graph components, Bayesian subclustering, solid k-mer expansion and best-first read correction.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `correct_reads_bayes_hammer` |
| **Method ID** | `SequenceAssembler.CorrectReadsBayesHammer` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of BayesHammer (Nikolenko, Korobeynikov, Alekseyev 2013, BMC Genomics 14 Suppl 1:S7) from ablab/spades v3.15.5 `assembler/src/projects/hammer` (`main.cpp`, `kmer_data.cpp`, `valid_kmer_generator.hpp`, `hamcluster.cpp`, `kmer_cluster.cpp`, `expander.cpp`, `read_corrector.cpp`, `hammer_tools.cpp`, `configs/hammer/config.info`), read as text. k = 21; reads are trimmed of `N` and Phred <= 4 ends; the k-mers of both strands get count, error-probability product and per-position quality sums; the components of the Hamming-distance-1 graph are subclustered by l-means with the BIC (centre quality > 0.995 and cluster quality > 0.9, or > 0.98); reads fully covered by solid k-mers make their k-mers solid (<= 25 rounds); every read is corrected by a best-first search from its longest solid stretch to the right and to the left. Reads without a solid k-mer or shorter than 21 are dropped; of a pair the surviving mate of a dropped partner becomes a single read. `spades.py` runs this stage by default before the assembler (not with `--only-assembler`, `--isolate`, `--rna`); `assemble_de_bruijn_spades` has the opt-in `bayesHammer` parameter for the same order.

With `libraries` the tool corrects several libraries at once as `spades.py` does: one k-mer index over all of them (`CorrectReadsBayesHammerLibraries`; R16-WP12: corrected reads of every library equal the real `spades.py` corrected FASTQ on 52 datasets of 2-3 libraries), per-library results in `libraries` (F2276).

The result lists the trimmed corrected reads (the real files pad the trimmed ends with `N`, available in C# as `Padded*Reads`). The ends are trimmed as `Read::trimNsAndBadQuality` / `trimLeftRight` do it: the left end is erased first and the right test then uses the shortened length, so after a left trim of `L` bases a bad right tail of at most `2L` bases stays in the read and is corrected. k-mers are numbered by the reference index (16 segments by `XXH3_64bits`, BooPHF rank inside a segment; `kmerOrder = spades`); this numbering decides the ties of equal-count k-mers and the order of the Hamming components, so `kmerOrder = ascending` (the earlier 2-bit order) corrects a few bases differently (30 of 300 generated datasets). Single thread, `tau > 1` is not ported (SPAdes never sets it), reads without quality get Phred 40. Oracles: real `spades.py --only-error-correction` reads (300 of 300 generated datasets equal, 2026-12-25) and `bayeshammer_oracle.py` (143 rows identical).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.BayesHammer.cs#L178](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.BayesHammer.cs#L178)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.5)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | No | Single reads (a library of unpaired reads); with `leftReads`/`rightReads` they are the library's single reads. |
| `qualities` | array<string\|null> | No | Phred quality strings of `reads` (one per read; omitted or a null element = constant quality 40). |
| `leftReads` | array<string> | No | Left mates of a paired library (same order as `rightReads`). |
| `leftQualities` | array<string\|null> | No | Quality strings of `leftReads`. |
| `rightReads` | array<string> | No | Right mates of a paired library. |
| `rightQualities` | array<string\|null> | No | Quality strings of `rightReads`. |
| `qualityOffset` | integer | No | `input_qvoffset` (`spades.py --phred-offset`: 33 or 64 documented, any 0..255 accepted, 40 verified on 100 real rows; this tool is `--only-error-correction`); omitted = `determine_offset` (quality character < ';' = 33, > 'K' = 64 within the first 10000 reads, otherwise an error). |
| `trimQuality` | integer | No | `input_trim_quality` (default 4). |
| `filterSingletons` | boolean | No | `count_filter_singletons` (default false; `spades.py` sets it for `--meta`/`--large-genome`). |
| `singletonThreshold` | number | No | `bayes_singleton_threshold` (default 0.995). |
| `nonSingletonThreshold` | number | No | `bayes_nonsingleton_threshold` (default 0.9). |
| `useHammingDistance` | boolean | No | `bayes_use_hamming_dist` (default false). |
| `hammerMode` | boolean | No | `bayes_hammer_mode` (default false): one cluster per Hamming component, every centre solid. |
| `initialRefine` | boolean | No | `bayes_initial_refine` (default true). |
| `useCorrectThreshold` | boolean | No | `correct_use_threshold` (default true). |
| `correctThreshold` | number | No | `correct_threshold` (default 0.98). |
| `expandMaxIterations` | integer | No | `expand_max_iterations` (default 25). |
| `maxIterations` | integer | No | `general_max_iterations` (default 1, as `spades.py`). |
| `defaultQuality` | integer | No | Phred value for reads given without quality (default 40; extension, hammer requires FASTQ). |
| `libraries` | array<object> | No | Several libraries in order: [{leftReads, leftQualities, rightReads, rightQualities, singleReads, singleQualities}] (instead of reads/leftReads/rightReads). |
| `kmerOrder` | string | No | `spades` (default): k-mer numbering of the `spades-hammer` perfect-hash index; `ascending`: the earlier 2-bit order. |
| `includeFastq` | boolean | No | Default false. True adds the FASTQ records that `spades.py --only-error-correction` writes: N-padded corrected reads and their quality lines (input offset, `offset+2` at trimmed positions). |
| `singletonFilter` | string | No | How `filterSingletons` recognises singletons: `cqf` (default; the counting quotient filter of spades-hammer, counts per k-mer fingerprint, so some single k-mers are kept and an over-filled filter loses counts) or `exact` (exact counts). |

## Output Schema

`leftReads`, `rightReads` (surviving pairs, same order), `singleReads` (mates of dropped partners in pair order, then the corrected single reads), `pairIndices` (input pair index of every surviving pair), `fastq` (with `includeFastq`: `{leftReads, leftQualities, rightReads, rightQualities, singleReads, singleQualities}`, else null), `libraries` (with the `libraries` input: `{leftReads, rightReads, singleReads, pairIndices}` per library; the top-level read arrays are then empty), counters of the last iteration `indexedKmers`, `solidKmers`, `nonReadCenters`, `expansionIterations`, `changedReads`, `changedNucleotides`, `uncorrectedNucleotides`, `totalNucleotides`, `iterations`.

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: unknown `kmerOrder`, quality count/length differs from the reads, a quality character outside Phred 0..93 for the offset, offset not determinable, unequal numbers of left and right reads |
| — | ArgumentOutOfRangeException: `maxIterations` < 1, negative `trimQuality`/`expandMaxIterations` |

## Examples

12 error-free copies of each 60-mer window of a 120 bp sequence plus one read with a low-quality substitution: the substitution is repaired, `changedReads = 1`, every other read unchanged (test `SingleSubstitution_InDeepCoverage_IsCorrectedToTheGenome`).
