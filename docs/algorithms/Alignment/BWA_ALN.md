# BWA-backtrack (bwa 0.7.17 `aln` + `samse` / `sampe`) and the files of bwa

| Field | Value |
|-------|-------|
| Test Unit ID | ASSEMBLY-DBG-001 (R33c; `abyss-pe aligner=bwa`) |
| Code | `Seqeron.Genomics.Alignment`: `BwaAln.cs`, `BwaSamsePe.cs`, `BwaFiles.cs`, `BwaMemIndexFiles.cs` (parts of `BwaMemIndex`) |
| MCP tools | `bwa_aln`, `bwa_index` (Alignment server) |
| Reference | lh3/bwa tag v0.7.17 (`bwtaln.c`, `bwtgap.c`, `bwase.c`, `bwape.c`, `bwaseqio.c`, `bwtindex.c`, `bntseq.c`, `bwa.c`, `main.c`, `utils.c`, `kseq.h`), read as text; Li H., Durbin R. (2009) Bioinformatics 25:1754-1760 |
| Oracle | the apt `bwa` 0.7.17-r1188 binary (`tools/review/oracles/B10/bwa_aln_real_oracle.py`) |

## API

- `AlignAln(reads, BwaAlnOptions)` -> `BwaSai`: `bwa aln`. Options `-n -o -e -i -d -l -k -m -t -M -O -E -R -q -L -N -I -Y -B -b -0 -1 -2`. `BwaSai.Write` / `Read` are the `.sai` file.
- `Samse(sai, reads, BwaSamseOptions)`: `bwa samse [-n] [-r]`; `Sampe(sai1, reads1, sai2, reads2, BwaSampeOptions)`: `bwa sampe [-a -o -n -N -c -s -A -r]` with the insert-size estimate of every batch.
  `-P` of `sampe` only preloads the index and has no counterpart.
- `AlnSamHeader(readGroupLine, commandLine)`: `@SQ`, `@RG`, `@PG`. `OmitOptionalFields` writes the eleven mandatory fields only; `AlignAlnSamse` returns SAM lines of `aln | samse` with default options.
- `FromFasta(path)`, `ReadReads(path)`, `ReadBamReads(path, which)`: the file inputs (FASTA / FASTQ through `FastaParser` / `FastqParser`, plain or gzip).
- `Save(prefix)`: `.amb .ann .bwt .pac .sa` of `bwa index`, byte for byte; `Load(prefix)` reads them.

## Steps

1. Reads: Casava filter, Phred+64 shift, barcode, quality trimming (`bwa_trim_read`, not below 35 bases), `/1` `/2` removed.
2. `aln`: per prefix a lower bound of differences (`bwt_cal_width`), then a best-first search over the FM-index with mismatches, gap opens and extensions, seed bound, per-score stacks
   (`bwt_match_gap`). Stack sizes follow the longest read of a batch of 262144.
3. `samse`: a random hit among the best (`drand48`, seed 11), approximate MAPQ, coordinates, banded global alignment of gapped hits, `MD` / `NM`, `XA`.
4. `sampe`: insert-size distribution from pairs with MAPQ >= 20, pairing of all hits of both ends (scores plus the log probability of the insert), pair MAPQ,
   Smith-Waterman rescue of the mate (`ksw_align`), `XA` for proper and discordant pairs.

## Reference behaviour kept

- `infer_isize` starts the standard deviation sum at -1.
- `AM` is 0 when the mate is unmapped; a hit that bridges the two strands leaves the read unmapped with its MAPQ.
- A pair with an end that has more than `-o` occurrences is neither paired nor given `XA`.
- Pairing moves an end to another hit without updating the reference length of its gaps.
- The random SA row and the `-N` / `-R` precedence (`-N` alone removes the `-R` limit) are those of the program.
- `bwa sampe` takes the options of the second `.sai`.
- `bwa bwasw` writes no `@PG` line, `mem`, `samse` and `sampe` do.

## Verification

Index files, `.sai` bytes and every SAM line (header included) are compared unchanged with the binary on random references with repeats, ambiguity codes and several sequences, single and
paired reads of 1-280 bases (FASTA, FASTQ, BAM), random option sets and indexes read from disk: 54 frozen cases (`TestData/Assembly/bwa_aln_r33c.jsonl.gz`, `BwaAln_Tests`) and about 3,000
further cases in development.

## Differences and limits

- Multiple threads are not used (the alignments do not depend on them).
- FASTA / FASTQ files are read by the canonical parsers of the library, which reject malformed records that `kseq` would accept (for example a truncated quality string).
  White space at the end of a FASTA title is not kept in the `.ann` comment.
- Real `sampe` aborts after printing when the names of a pair differ and fails on files of different length; the library throws `ArgumentException`.
- `CL` of `@PG` is the caller's text: a library call has no command line.
- The in-memory constructor suits references of a few megabases; larger ones are indexed with `bwa index` and read with `Load`.
