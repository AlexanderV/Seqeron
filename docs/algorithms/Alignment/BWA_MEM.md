# BWA-MEM (bwa 0.7.17 `mem`): single- and paired-end SAM

| Field | Value |
|-------|-------|
| Test Unit ID | ASSEMBLY-DBG-001 (R19a region list, R25c SAM and paired end) |
| Code | `Seqeron.Genomics.Alignment`: `BwaMem.cs`, `BwaMemKsw.cs`, `BwaMemKswAlign.cs`, `BwaMemSam.cs`, `BwaMemPaired.cs` |
| MCP tool | `bwa_mem` (Alignment server) |
| Reference | lh3/bwa tag v0.7.17 (`bwamem.c`, `bwamem_pair.c`, `bwamem_extra.c`, `bwa.c`, `bwt.c`, `ksw.c`, `fastmap.c`), read as text; Li H. (2013) arXiv:1303.3997 |
| Oracle | the apt `bwa` 0.7.17-r1188 binary (`tools/review/oracles/B10/bwa_mem_real_oracle.py`, `bwa_mem_sam_real_oracle.py`) |

## API

- `new BwaMemIndex(names, sequences)`: the FM-index of the sequences and their reverse complements (`bwa index`).
- `Align(read)`: the regions of `mem_align1`; `ReportedRegions`, `ApproximateMapq`, `Locate`.
- `AlignSingleEnd(reads, options, samOptions)`: `bwa mem ref reads.fq`; one list of `BwaMemSamRecord` per read.
- `AlignPairedEnd(pairs, options, samOptions)`: `bwa mem ref 1.fq 2.fq`; records of both ends per pair and the insert-size distributions per batch.
- `BwaMemOptions.ForReadType("pacbio" | "ont2d" | "intractg")` (`-x`), `WithMatchScore` (`-A`); `BwaMemSamOptions`: `-a -Y -M -5 -q -P -S -R -C -K -I`.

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

## Validation

Every SAM record line (all fields and tags) equals the real binary on the frozen corpora `bwa_mem_sam_r25c_{se,selong,pe}` (11,000 single reads, 300 long reads with the `-x` presets, 3,600 pairs;
options `-a -Y -M -5 -q -h -T -A -R -C -y -k -w -d -c -U -P -S -m -I -K`, Phred qualities, `N` / IUPAC letters, `N` runs in the reference, `/1` `/2` names).

## Not implemented

ALT contigs (`.alt`, `-j`, the `pa` tag), `-p` smart pairing, `-H` header insertion, `-V` (`XR`), multiple threads (the output equals `-t 1`; batches are set with `BatchBases`, as `-K`), reading an index
written by `bwa index`, `bwa aln` / `bwa bwasw`. The suffix array is built by prefix doubling: the index suits references of a few megabases.
