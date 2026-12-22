# B10 R19c: `show-tiling`, promer `show-snps` / `show-aligns` hand-off (F1671-F1673)

Status: **DONE in R20b (F1870-F1879): `ShowTiling`, promer `show-snps` and `show-aligns` equal the real 3.23 binaries on all frozen and fresh runs (see `docs/Evidence/ASSEMBLY-COMPARE-001-Evidence.md`).** The text below is the original R19c hand-off. Original status: **not implemented** in the R19c work package (F1670-F1689). Reason: not a missing artifact but the size of the fit: the three tools have no source in the repository, the published `show-tiling` / `show-snps` sources may not be downloaded, built or run
(campaign rule), so the behaviour has to be fitted to the installed MUMmer 3.23 binaries (`/usr/bin/show-tiling`, `/usr/bin/show-snps`, `/usr/bin/show-aligns`, apt `mummer`), which are the oracle. Everything needed for that fit is frozen:

| Corpus (`tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/`) | Content |
|---|---|
| `mummer_r19c_tiling_real_oracle.jsonl.gz` | 160 real `nucmer` deltas (`delta`, `refs`, `qrys`) of contigs (reverse-complemented, diverged, repeat, inserted, chimeric, origin-spanning, two references, unrelated) and 37 real `show-tiling` runs each (`args`, `out`, `err`, `rc`, `files` = the `-p` / `-t` / `-u` files) |
| `mummer_r19c_promertools_real_oracle.jsonl.gz` | 100 real `promer` deltas with 40 `show-coords`, 12 `show-snps`, up to 16 `show-aligns` and 37 `show-tiling` runs each |

Regenerate: `python3 tools/review/oracles/B10/mummer_r19c_real_oracle.py promertools 1900 100 OUT` and `... tiling 1901 160 OUT` (needs `mummer` on PATH), then `gzip_corpora.py`.

## `show-tiling` facts already read from the runs (default options, nucmer deltas; pinned by `ShowTiling_Corpus_FollowsTheDocumentedPlacementRule_OfTheDefaultOutput`)

- Output per reference: `>REF LEN bases`, then one line per tiled contig: `start end gap length coverage identity orientation id` (tab separated).
- A tile covers the whole contig: forward contig `start = S1 - (Q1 - 1)`, reverse contig `start = S1 - (length - Q1)` (Q1 = the query coordinate that aligns at S1), `end = start + length - 1`; tiles may start below 1 or end above the reference length.
- `gap` = start of the next tile - end - 1 (so negative for overlaps); the last tile's gap is `reference length - end`.
- `coverage` = aligned contig bases / contig length (two decimals), `identity` = 100 x (1 - errors / aligned length).
- `-a`: the alignment lines of the tiled contigs instead (`S1 E1 S2 E2 LEN1 LEN2 IDY refLen qryLen covR covQ ref qry`); `-u FILE`: the same lines of the contigs not tiled (identity below `-i`, coverage below `-v`, ambiguous repeats); `-t FILE`: `##REF N LEN bases, 00000000 checksum.` + `#ID(offset) [] LEN bases, 00000000 checksum. {1 LEN} <START END>`; `-p FILE`: `>pseudo_used_REF` + the 60-column pseudo molecule.
- `-i` thresholds the identity of a contig (nucmer default 90, promer 55), `-v` the coverage (95 / 50), `-V` the coverage difference that decides whether one cluster of a contig is better than another (10 / 30), `-g` the maximum gap of a cluster (1000 / unlimited), `-l` the minimum contig length (1), `-c` circular reference; `-R` (random placement of repeats) uses `rand()` and is excluded.

## To do (DOABLE)

1. `ShowTiling(delta, options)` in `GenomeAssemblyAnalyzer.ShowCoords.cs` or a new `GenomeAssemblyAnalyzer.ShowTiling.cs`: cluster the alignments of a contig per reference and strand with `-g`, score clusters (nucmer: sum of the alignment lengths; promer: extent), apply `-i` / `-v` / `-V`, place, then the four outputs; first the 5920 nucmer default and `-a` / `-u` / `-t` / `-p` runs, then the thresholds, then `-c` and `-x`.
2. `show-snps` of PROMER deltas (amino acid sequences from the translated frames; columns `[P1] [SUB] [P2] | [BUFF] [DIST] | [R] [Q] | [FRM] [TAGS]`) and `show-aligns` of PROMER deltas (amino acid alignment, BLOSUM62 match line): the port's `ShowSnps` / `ShowAligns` refuse / print nucleotide text for them; pinned by the two `..._IsNotModelled_OpenDifference` tests, which must be turned into replay tests when done.
