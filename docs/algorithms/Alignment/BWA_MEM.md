# BWA-MEM (bwa 0.7.17 `mem`): single- and paired-end SAM

| Field | Value |
|-------|-------|
| Test Unit ID | ASSEMBLY-DBG-001 (R19a region list, R25c SAM and paired end, R26c ALT / `-p` / `-H` / `-V` / index files) |
| Code | `Seqeron.Genomics.Alignment`: `BwaMem.cs`, `BwaMemKsw.cs`, `BwaMemKswAlign.cs`, `BwaMemSam.cs`, `BwaMemPaired.cs`, `BwaMemIndexFiles.cs` |
| MCP tool | `bwa_mem` (Alignment server) |
| Reference | lh3/bwa tag v0.7.17 (`bwamem.c`, `bwamem_pair.c`, `bwamem_extra.c`, `bwa.c`, `bwt.c`, `bntseq.c`, `bwtindex.c`, `kseq.h`, `ksw.c`, `fastmap.c`), read as text; Li H. (2013) arXiv:1303.3997 |
| Oracle | the apt `bwa` 0.7.17-r1188 binary (`tools/review/oracles/B10/bwa_mem_real_oracle.py`, `bwa_mem_sam_real_oracle.py`, `bwa_mem_r26c_oracle.py`) |

## API

- `new BwaMemIndex(names, sequences)`: the FM-index of the sequences and their reverse complements (`bwa index`);
  `new BwaMemIndex(names, sequences, comments, altContigs)` adds the FASTA header comments and the ALT contigs (`ParseAltFile` reads a `.alt` file).
- `BwaMemIndex.Load(prefix, ignoreAlt)`: the files of `bwa index` (`.bwt .sa .pac .ann .amb`, `.alt` when present; `PREFIX.64.*` preferred as in `bwa`); `ignoreAlt` is `-j`.
- `AlignSmartPairing(reads, options, samOptions)`: `bwa mem -p`; records per input read, a flag per read "aligned as a mate" and the insert-size distributions per batch.
- `Align(read)`: the regions of `mem_align1`; `ReportedRegions`, `ApproximateMapq`, `Locate`.
- `AlignSingleEnd(reads, options, samOptions)`: `bwa mem ref reads.fq`; one list of `BwaMemSamRecord` per read.
- `AlignPairedEnd(pairs, options, samOptions)`: `bwa mem ref 1.fq 2.fq`; records of both ends per pair and the insert-size distributions per batch.
- `BwaMemOptions.ForReadType("pacbio" | "ont2d" | "intractg")` (`-x`), `WithMatchScore` (`-A`); `BwaMemSamOptions`: `-a -Y -M -5 -q -P -S -R -C -K -I -V` (`ReferenceCommentTag`), `-H` (`HeaderLines`, `ReadHeaderFile`).
  `-h INT,INT` = `BwaMemOptions.MaxXaHits` / `MaxXaHitsAlt`.
- `SamHeader(samOptions)`: the header of `bwa_print_sam_hdr`, ending with `@PG ID:bwa PN:bwa VN:0.7.17-r1188`; `CL` is written when `CommandLine` is given (the program writes its own command line); `OmitProgramLine` drops the line.
- Files: `FromFasta(path)`, `ReadReads(path)` (FASTA / FASTQ, plain or gzip, through `FastaParser` / `FastqParser`) and `Save(prefix)` (the files of `bwa index`), see [BWA-backtrack and bwa files](BWA_ALN.md).

## Steps

1. Seeding: SMEMs, re-seeding of long SMEMs, the third (LAST-like) round (`mem_collect_intv`).
2. Chaining (`mem_chain`, `mem_chain_flt`, `mem_flt_chained_seeds`) and banded Smith-Waterman extension with Z-drop (`mem_chain2aln`).
3. `mem_sort_dedup_patch`, `mem_mark_primary_se` (hash tie-break on the read number).
4. Paired end only: `mem_pestat` over the batch (pairs with a unique best hit of each end on one sequence; percentiles, outlier bounds, mean and standard deviation per orientation FF / FR / RF / RR);
   `mem_matesw` (local alignment `ksw_align2` of the mate in the window of every hit within `-U` of the best, at most `-m` hits, skipped for orientations already satisfied); `mem_pair` (score of a pair =
   sum of the hit scores + 0.721 log(2 erfc(|insert - mean| / (std sqrt 2))) x `-A`); `mem_sam_pe` (pair MAPQ, promotion of the chosen hits, flag 0x2, fallback to two single-end outputs).
5. SAM (`mem_reg2aln`, `mem_aln2sam`): CIGAR by the banded global alignment `ksw_global2` (band inferred from the score, doubled up to three times), `NM`, `MD` (indels leftmost on both strands),
   clipping, supplementary / secondary flags, the MAPQ cap of supplementary records, `SA`, `XA` (`mem_gen_alt`), `MC`, `AS`, `XS`, `RG`.

Fidelity details reproduced: a rescued hit has `truesc = 0` and therefore an ungapped or minimal-band CIGAR; `ksw_u8` / `ksw_i16` are emulated lane by lane (their second-best score enters `csub`);
the unstable `ks_introsort` order of ties; `MAPQ` factor `(int) log 50 = 3`.

## ALT contigs, smart pairing, header and index files

- **ALT contigs.** A region on an ALT contig has `is_alt`. `mem_chain_flt` does not let an ALT chain shadow a primary-assembly chain. `mem_mark_primary_se` ranks all hits, then marks the primary-assembly hits again
  among themselves; a shadowed ALT hit gets `secondary = INT_MAX`, a primary-assembly hit shadowed by a better ALT hit gets `alt_sc` and the tag `pa:f:score/alt_sc`. ALT records keep soft clipping and the full
  sequence, their MAPQ is not capped by the primary; `XA` uses the second `-h` value (200) for a read with ALT hits; in pairs the best ALT hit of an end is written as an extra supplementary record; `@SQ` lines carry `AH:*`.
- **`-p`.** Per batch (even number of reads with at least `-K` bases) adjacent reads with the same name are pairs, the others are aligned single-end and numbered first; the insert size comes from the pairs.
- **`-H`.** Lines starting with `@` are inserted after `@SQ`; a line starting with `@SQ` replaces the `@SQ` lines of the index; `\t \n \r \\` are expanded; the `-R` line comes last (and is expanded twice, as `bwa` does).
- **Index files.** The packed BWT with its occurrence counts, the sampled suffix array (`bwt_sa` walks to a sampled row) and `.pac` are used in their own layout, so a loaded index is not limited to small references.

## Validation

Every SAM record line (all fields and tags) equals the real binary on the frozen corpora `bwa_mem_sam_r25c_{se,selong,pe}` (11,000 single reads, 300 long reads with the `-x` presets, 3,600 pairs;
options `-a -Y -M -5 -q -h -T -A -R -C -y -k -w -d -c -U -P -S -m -I -K`, Phred qualities, `N` / IUPAC letters, `N` runs in the reference, `/1` `/2` names).

`bwa_mem_r26c_{alt,smart,hdr}` (340 references indexed by the real `bwa index`, 8,655 records): every record line and every header line except `@PG`, once with the index read from the files of `bwa index`
(`-a is` / `bwtsw`, `-6`, `bwt2sa -i 1/8/128`) and once with the index built in memory; ALT contigs (single, paired and `-p` layouts, `-j`, all contigs ALT, reshuffled order), `-p` (batches that split pairs,
repeated names), `-H` strings and files, `-R`, `-V`, `-C`.

## Not implemented

Multiple threads (the output equals `-t 1`; batches are set with `BatchBases`, as `-K`),
`bwa aln` / `samse` / `sampe` are [BWA-backtrack](BWA_ALN.md); `bwa bwasw` is [BWA-SW](BWA_SW.md). The in-memory constructor builds the suffix array by prefix doubling and suits references of a few megabases; larger references are indexed with `bwa index` and read with `Load`.
