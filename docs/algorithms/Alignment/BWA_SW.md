# BWA-SW (bwa 0.7.17 `bwasw`): long reads and contigs, single and paired end SAM

| Field | Value |
|-------|-------|
| Test Unit ID | ASSEMBLY-SCAFFOLD-001 (R32c; `abyss-pe aligner=bwasw`) |
| Code | `Seqeron.Genomics.Alignment`: `BwaSw.cs`, `BwaSwPair.cs` (a part of `BwaMemIndex`) |
| MCP tool | `bwa_bwasw` (Alignment server) |
| Reference | lh3/bwa tag v0.7.17 (`bwtsw2_core.c`, `bwtsw2_aux.c`, `bwtsw2_chain.c`, `bwtsw2_pair.c`, `bwtsw2_main.c`, `bwt_lite.c`, `bntseq.c`, `ksw.c`, `ksort.h`), read as text; Li H., Durbin R. (2010) Bioinformatics 26:589-595 |
| Oracle | the apt `bwa` 0.7.17-r1188 binary (`tools/review/oracles/B10/bwa_sw_real_oracle.py`, `abyss_bwasw_real_oracle.py`) |

## API

- `BwaMemIndex` is the index, as for [BWA-MEM](BWA_MEM.md) (built in memory, or `Load` of the files of `bwa index`).
- `AlignBwaSw(reads, options)`: `bwa bwasw ref reads`; one list of `BwaMemSamRecord` per read (at least one record).
- `AlignBwaSwPaired(pairs, options)`: `bwa bwasw ref 1.fq 2.fq`; entries `2i` / `2i + 1` are the two reads of pair `i`.
- `BwaSwHeader()`: the `@SQ` lines (`bwasw` writes no `AH`, `@PG` or `@RG`).
- `BwaSwOptions`: `-a -b -q -r -T -w -m -c -z -s -N -G -I -M -H -S -C`; `-T` and `-c` are multiplied by `-a`, as the program does.

## Steps

1. The read is indexed (`bwt_lite`); its prefix DAG is traversed against the prefix trie of the reference (the FM-index), keeping the Z best nodes (`bsw2_core`).
2. Hits are resolved to coordinates, duplicates removed, unique seeds chained and weak chains dropped (`bsw2_chain_filter`).
3. Left and right extension with `ksw_extend`; overlapping hits on the read resolved (`-m`); a random one of equally best hits (`drand48`, seed 11) comes first.
4. If a hit has fewer than `-N` seeds, the reversed read is aligned too and the two hit sets merged.
5. Paired end: insert-size distribution of the batch (at least 8 confident pairs), mate rescue by `ksw_align` in the expected window, then fixing / moving / rescuing hits (`bsw2_pair`).
6. CIGAR by `bwa_gen_cigar2`, alignments crossing a sequence boundary cut (`fix_cigar`), MAPQ, tags `AS XS XF XE NM XN XT`.

## Reference behaviour kept

- Records of unmapped reads are `name 4 * 0 0 * * 0 0 SEQ QUAL` also in paired mode (no pair flags).
- An ambiguous read base becomes a random base; a read with fewer than the score threshold of unambiguous bases is unmapped.
- The length-dependent threshold is `max(T, c * ln(length))`, and the band is narrowed for short reads.
- Pair rescue and the mate fields use the options of the last read of the batch.
- A batch is at least 10,000,000 bases and an even number of reads (`BatchBases`).

## Verification

Every output line equals the binary's on random, tandem-repeat, duplicated and many-short-contig references (single and paired reads of 36-2500 bp, FASTA and FASTQ, chimeras, `N`, lower case,
all options above, indexes read from disk): 90 frozen cases (`TestData/Assembly/bwa_sw_real_oracle.jsonl.gz`, `BwaSw_Tests`) and further seeds in development.

## Not implemented

Multiple threads (the output is that of `-t 1`). Reads and reference can be read from FASTA / FASTQ files (`ReadReads`, `FromFasta`) and the index written with `Save`, see [BWA-backtrack and bwa files](BWA_ALN.md). The DAG traversal is meant for long reads against
references up to a few megabases when the index is built in memory.
