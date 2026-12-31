# call_variants_in_peaks

Variants inside peak regions from SAM alignments (MACS3 callvar, --fermi auto|on|off).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `call_variants_in_peaks` |
| **Method ID** | `EpigeneticsAnalyzer.CallVariantsInPeaks` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Ports `macs3 callvar` (SAPPER, `callvar_cmd.py`, `Signal/{PosReadsInfo,VariantStat,PeakVariants,RACollection,ReadAlignment}.py`) (`--fermi auto|on|off`): per peak the reads overlapping it (SAM text or binary BAM decoded by `BamReader` and processed as the SAM text `samtools view -h` prints for it (all 78 `macs3 callvar` oracle cases give the same VCF rows from a BAM written by `BamWriter`), FLAG/MAPQ filters, at most `maxDuplicates` identical consecutive reads, the top 5 % of reads by edit count removed) rebuild the reference from CIGAR + MD, every position gets treatment and control allele counts with Phred base qualities, the two top alleles are scored by four binomial-quality models (homozygous major / minor, heterozygous without / with allele preference, BIC) and the best model's genotype is reported when its genotype quality passes the cut-offs. Deletions of neighbouring bases are merged and anchored exactly as `PeakVariants.fix_indels` does, including its `str(bytes)` anchor quirk. Options are single precision as in the Cython code (`-g` / `-G` are truncated to integers). `vcf` is the text macs3 writes (Python `%.2f` rounding, `##source=MACS_V3.1.0`). Checked against `macs3 callvar` 3.1.0 on 74 simulated runs (option sweeps and edge cases) (rows identical).

`--fermi auto` (default) and `--fermi on` assemble the reads of each peak locally with a C# port of fermi-lite (`FermiLiteAssembler`: k-mer count hash and best-first error correction, FMD-index unitigs, edge/tip/bubble cleaning with `MAG_F_NO_SIMPL` as MACS3 passes it), align every unitig (and its reverse complement) to the reference of the peak with the float Smith-Waterman of `swalign.c` (match 2, mismatch -3, gap open -10, gap extension -2), drop unitigs below 1.5 score per alignment column, map the reads that are substrings of a unitig onto it, re-assemble the unmapped reads with the overlap and half of it, and call the variants from the unitig columns (`UnitigRAs.get_variant_bq_by_ref_pos`). `auto` assembles a peak only when its first-pass calls contain an indel or a reference-biased 0/1 call (allele ratio >= 0.85 and the reference allele on top) and, without an indel, revisits just those positions; `on` assembles every peak and calls the whole peak from the unitigs; `off` is the first pass. With `on`, a peak whose reads give no unitig makes macs3 fail with a `TypeError`, the tool reports an error. Differences from macs3 3.1.0: reads are taken from the peak's chromosome only (macs3's BAM reader does not compare the chromosome of a record and returns the reads of neighbouring chromosomes from a shared BGZF block); a peak whose reads contain `N` CIGAR operations and shorten the rebuilt reference below the peak fails (macs3 dies with IndexError).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.CallVariants.cs#L131](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.CallVariants.cs#L131)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `peaks` | string | Yes | Peak rows: 'chrom start end' per line (BED, 0-based half-open; further columns ignored) |
| `treatmentSam` | string | No | Treatment alignments as SAM text with @SQ header lines, coordinate sorted, MD tags unless references are given; omit when `treatmentBamBase64` is given |
| `controlSam` | string | No | Control alignments as SAM text (-c); omit for none |
| `references` | array | No | Reference sequences (`name`, `sequence`); when given the MD tags of both SAM inputs are computed from them (samtools calmd) |
| `minBaseQuality` | integer | No (default 20) | Minimum base quality (-Q) |
| `maxDuplicates` | integer | No (default 1) | Maximum duplicate reads kept per position/strand/CIGAR (-D) |
| `minHeterozygousGenotypeQuality` | number | No (default 0) | Minimum genotype quality of a heterozygous call (-g, truncated to an integer) |
| `minHomozygousGenotypeQuality` | number | No (default 0) | Minimum genotype quality of a homozygous call (-G, truncated to an integer) |
| `top2AllelesMinRatio` | number | No (default 0.8) | Minimum top2/top1 allele count ratio for a heterozygous call (--top2alleles-mratio) |
| `minAlternativeAlleleCount` | integer | No (default 2) | Minimum alternative allele count (--altallele-count) |
| `maxAlleleRatio` | number | No (default 0.95) | Maximum allele ratio of the major allele in a heterozygous call (--max-ar) |
| `fermi` | string | No (default auto) | Local assembly with fermi-lite (-F / --fermi): auto, on or off |
| `fermiOverlap` | integer | No (default 30) | Minimal read overlap of the assembly (--fermi-overlap); the second round uses half of it |
| `includeVcfHeader` | boolean | No (default true) | Include the VCF header in vcf |
| `fileDate` | string | No | ##fileDate of the VCF header (yyyyMMdd); default today |
| `treatmentBamBase64` | string | No | Treatment alignments as a binary BAM file (base64), coordinate sorted, MD tags unless references are given; alternative to `treatmentSam` |
| `controlBamBase64` | string | No | Control alignments as a binary BAM file (base64); alternative to `controlSam` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variants` | array | Variants in VCF order (chromosome, 0-based position, alleles, quality, model, mutation type, genotype, depths, top-2 allele counts per strand and sample, BIC values, allele ratio, PL) |
| `vcf` | string | The VCF text macs3 callvar writes |

## Errors

| Code | Message |
|------|---------|
| 1001 | peaks is null, or not exactly one of treatmentSam / treatmentBamBase64 |
| 1003 | An unknown fermi mode, a peak that --fermi on cannot assemble (macs3: TypeError), a malformed peak row or SAM record, unsorted records, an unknown reference, a duplicate or empty reference name, a negative altallele count, or an N-operation read that shortens a peak's reference |

## Examples

### Example: One homozygous SNV in 16 reads (no control, MD tags computed from the reference)

```json
{"tool": "call_variants_in_peaks", "arguments": {"peaks": "chr1\t0\t55\n", "treatmentSam": "<16 reads of 25M, SAM text>", "references": [{"name": "chr1", "sequence": "<60 bp>"}], "includeVcfHeader": false}}
```

**Response (vcf row, as `macs3 callvar --fermi off` 3.1.0 writes it for the same alignments):**
```
chr1	25	.	G	T	3	.	M=homo;MT=SNV;DPT=16;DPC=0;DP1T=16T;DP2T=0G;DP1C=0T;DP2C=0G;SB=16,0,0,0;DBIC=7.19;BICHOMOMAJOR=0.00;BICHOMOMINOR=294.73;BICHETERNOAS=24.96;BICHETERAS=7.19;AR=1.00	GT:DP:GQ:PL	1/1:16:3:639,3,0
```
