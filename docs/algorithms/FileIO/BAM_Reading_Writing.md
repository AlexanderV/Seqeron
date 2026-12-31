# BAM Reading and Writing (binary alignments)

Research-grade, alpha, not for clinical or diagnostic use.

| Field | Value |
|-------|-------|
| Algorithm Group | FileIO |
| Test Unit ID | IO-BAM-001 (reader and writer added by B15 audit R6-A1; BAI/CSI indexes and region queries stay with B27) |
| Related Projects | Seqeron.Genomics.IO, Seqeron.Genomics.Annotation (peak calling, ChromHMM, callvar, Bismark), Seqeron.Mcp.Annotation |
| Implementation Status | Production (reader, writer); CRAM not provided |
| Last Reviewed | 2026-12-30 |

## 1. Overview

BAM is the BGZF-compressed binary form of SAM.[1] `BamReader` decodes a BAM file to its header text, its binary reference list and its alignment records (`SequenceIO.SamRecord`, positions 1-based as in SAM); `BamFile.ToSamLines()` prints them as `samtools view -h` does. `BamWriter` encodes SAM text lines or records as BAM. Both sit on `BgzfReader` / `BgzfWriter`.

## 2. Format

Uncompressed stream (SAMv1 section 4.2):[1] magic `BAM\1`, `l_text` + header text, `n_ref` references (`l_name`, NUL-terminated name, `l_ref`), then records: `block_size`, `refID`, `pos` (0-based), `l_read_name`, `MAPQ`, `bin`, `n_cigar_op`, `flag`, `l_seq`, `next_refID`, `next_pos`, `tlen`, `read_name`, `cigar` (`len << 4 | op`, op in `MIDNSHP=X`), 4-bit `seq` (`=ACMGRSVTWYHKDBN`), `qual` (Phred, `0xFF` = absent) and auxiliary fields `tag`, `type`, value, with types `A c C s S i I f Z H B`.

Reader rules: `refID = -1` is `*`; `next_refID` equal to `refID` is `=`; `n_cigar_op = 0` is `*`; `l_seq = 0` gives SEQ and QUAL `*`; integer tags of every width read as SAM `i`; `float` tags are printed with six significant digits (`%g`, as htslib) in the text and kept exact in the records; a CIGAR of more than 65535 operations is stored as `<l_seq>S<ref_len>N` with the CIGAR in a `CG:B:I` tag (section 4.2.2) and restored on reading; a header text without `@SQ` lines is completed from the binary reference list.

Writer rules (htslib `sam_parse1`): references come from the `@SQ` lines, a record naming another reference is an error, an `i` tag takes the smallest of `c C s S i I` that holds it, `bin` is `reg2bin(pos, pos + reference span)` of SAMv1 section 5.3 (span 1 without a reference-consuming CIGAR), the header ends its own BGZF block and a record is not split across blocks (`BgzfWriter.FlushBlockIfNeeded`). The compressed bytes depend on the deflate implementation and level; the uncompressed content is the same as samtools'.

## 3. Verification

Oracle `samtools` 1.19.2 (`tools/review/oracles/B15/bam_samtools_oracle.py`): 42 generated SAM files (single-end, paired-end, gapped / N / clipped / padded CIGARs, unmapped, secondary and supplementary flags, absent SEQ / QUAL, IUPAC bases, every tag type and integer width, B arrays of every subtype, multi-block files, a 65600-operation CIGAR) plus the SAM text of 15 real `bismark` v0.24.2 runs. The reader's text equals `samtools view -h` of each BAM, and the writer's decompressed bytes equal the decompressed `samtools view -b` bytes (`BamReaderWriter_Tests`, 193 tests). The consumers (callpeak / hmmratac BAM and BAMPE, ChromHMM `BinarizeBam`, callvar, `bismark --bam`) are checked against `macs3` 3.1.0, the ChromHMM jar and Bismark (`EpigeneticsAnalyzer_BamInput_Tests` and the BAM tests of `..._CallVariants_Tests`, `..._ChromHmmPrep_Tests`, `..._BismarkMainOutputs_Tests`).

## 4. Not provided

CRAM, BAI / CSI indexes and region queries, BAM sorting, and the `tag2cigar` for BAM files with the `CG` tag on a record of at most 65535 operations (left as the file has it).

## References

1. The SAM/BAM Format Specification Working Group. Sequence Alignment/Map Format Specification, SAMv1 (hts-specs), sections 4 (BAM), 4.1 (BGZF), 4.2.2 (long CIGAR), 5.3 (`reg2bin`).
2. htslib `sam.c` (`sam_parse1`, `bam_read1`, `sam_format1`), `bgzf.c`; samtools 1.19.2 `view`.
3. Zhang Y et al. Model-based analysis of ChIP-Seq (MACS). Genome Biol 2008;9:R137; MACS3 3.1.0 `IO/Parser.py`.
