# trim_read_pairs

The cutadapt read-processing pipeline (5.2 reference; 4.4 behaviours opt-in) for single-end and paired-end reads in cutadapt's order: -u/-U cuts, --nextseq-trim, -q/-Q quality trimming, adapter removal (read 1: -a/-g/-b, read 2: -A/-G/-B, or --pair-adapters: the i-th adapters of both reads must match together), -l/-L, --trim-n, --length-tag, --strip-suffix, -x/-y, --zero-cap, --rename, then the filters -m, -M (LEN or LEN1:LEN2), --max-n, --max-ee, --max-aer, --discard-casava, --discard-trimmed, --discard-untrimmed with --pair-filter any|both|first (when only one read has adapters, --discard-untrimmed uses 'both'). interleaved = true reads one list of alternating read 1 / read 2 (names must pair up) and writes the surviving pairs interleaved. Returns the surviving reads and cutadapt's read counts (too_short, too_long, too_many_n, ..., read1/read2_with_adapter). Single-end input leaves reads2 null. Also as cutadapt 5.2: --revcomp (single-end: the reverse complement; paired: the swapped pair), --poly-a (after adapter removal; paired: poly-A tails of read 1, poly-T heads of read 2), -x/-y read name prefix/suffix, --rename templates, the check that the read names of a pair match, and the statistics report (report = full | minimal | json, returned as reportText). The adapter index for anchored adapters is on by default (--no-index: adapterIndex = false). Demultiplexing as cutadapt does it: output (and pairedOutput) with {name} (adapter of read 1; untrimmed reads go to 'unknown' or untrimmedOutput) or with {name1} and {name2} (combinatorial); adapter names are the name= / FASTA names, else 1, 2, ... over read 1 then read 2 adapters. The side outputs untrimmedOutput, tooShortOutput, tooLongOutput (with their paired variants) and infoFile / restFile / wildcardFile are returned as 'files' (path = the given name, nothing is written to disk) and texts. Validated against cutadapt 4.4: 201 pipeline runs, 330 demultiplexing / side-output runs and 600 report / rename / poly-a runs, 0 differences. -L, --length-tag, --strip-suffix, --zero-cap, --discard-casava, --max-aer and infoFilePaired follow cutadapt 5.2 (checked against cutadapt 4.4 runs, which lacks --max-aer and --info-file-paired: those against equivalent 4.4 runs). Not options here because they do not change the records: -j (threads), --compression-level, --fasta, --quiet.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `trim_read_pairs` |
| **Method ID** | `SequenceAssembler.RunCutadaptPipeline` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The cutadapt read-processing pipeline (5.2 reference; 4.4 behaviours opt-in) for single-end and paired-end reads in cutadapt's order: -u/-U cuts, --nextseq-trim, -q/-Q quality trimming, adapter removal (read 1: -a/-g/-b, read 2: -A/-G/-B, or --pair-adapters: the i-th adapters of both reads must match together), -l/-L, --trim-n, --length-tag, --strip-suffix, -x/-y, --zero-cap, --rename, then the filters -m, -M (LEN or LEN1:LEN2), --max-n, --max-ee, --max-aer, --discard-casava, --discard-trimmed, --discard-untrimmed with --pair-filter any|both|first (when only one read has adapters, --discard-untrimmed uses 'both'). interleaved = true reads one list of alternating read 1 / read 2 (names must pair up) and writes the surviving pairs interleaved. Returns the surviving reads and cutadapt's read counts (too_short, too_long, too_many_n, ..., read1/read2_with_adapter). Single-end input leaves reads2 null. Also as cutadapt 5.2: --revcomp (single-end: the reverse complement; paired: the swapped pair), --poly-a (after adapter removal; paired: poly-A tails of read 1, poly-T heads of read 2), -x/-y read name prefix/suffix, --rename templates, the check that the read names of a pair match, and the statistics report (report = full | minimal | json, returned as reportText). The adapter index for anchored adapters is on by default (--no-index: adapterIndex = false). Demultiplexing as cutadapt does it: output (and pairedOutput) with {name} (adapter of read 1; untrimmed reads go to 'unknown' or untrimmedOutput) or with {name1} and {name2} (combinatorial); adapter names are the name= / FASTA names, else 1, 2, ... over read 1 then read 2 adapters. The side outputs untrimmedOutput, tooShortOutput, tooLongOutput (with their paired variants) and infoFile / restFile / wildcardFile are returned as 'files' (path = the given name, nothing is written to disk) and texts. Validated against cutadapt 4.4: 201 pipeline runs, 330 demultiplexing / side-output runs and 600 report / rename / poly-a runs, 0 differences. -L, --length-tag, --strip-suffix, --zero-cap, --discard-casava, --max-aer and infoFilePaired follow cutadapt 5.2 (checked against cutadapt 4.4 runs, which lacks --max-aer and --info-file-paired: those against equivalent 4.4 runs). Not options here because they do not change the records: -j (threads), --compression-level, --fasta, --quiet.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.CutadaptPipeline.cs#L200](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.CutadaptPipeline.cs#L200)
- Algorithm: [Quality Trimming](../../../algorithms/Assembly/Quality_Trimming.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads1` | array | Yes | Reads of read 1 (or the interleaved list read1, read2, read1, read2, ... when interleaved = true), each {name, sequence, quality?}; quality is required for -q/-Q, --nextseq-trim and --max-ee. |
| `reads2` | array | No | Reads of read 2, same count and order as reads1; omit for single-end (or interleaved) input. |
| `interleaved` | boolean | No | cutadapt --interleaved: reads1 holds alternating read 1 / read 2 records; the output is interleaved too. (default: false) |
| `adapters1` | array | No | Read 1 adapters as cutadapt options, each '-a SPEC', '-g SPEC' or '-b SPEC' (SPEC notation as in trim_adapters). |
| `adapters2` | array | No | Read 2 adapters as cutadapt options, each '-A SPEC', '-G SPEC' or '-B SPEC'. |
| `adapterFiles` | array | No | FASTA texts for the 'file:' notation: {path, content}. |
| `errorRate` | number | No | Maximum error rate (cutadapt -e). (default: 0.1) |
| `minOverlap` | integer | No | Minimum overlap (cutadapt -O). (default: 3) |
| `times` | integer | No | Adapter removal rounds per read (--times); must be 1 with pairAdapters. (default: 1) |
| `indels` | boolean | No | Allow indels (false = --no-indels). (default: true) |
| `adapterWildcards` | boolean | No | IUPAC codes in adapters (false = -N). (default: true) |
| `readWildcards` | boolean | No | IUPAC codes in reads (--match-read-wildcards). (default: false) |
| `action` | string | No | cutadapt --action: 'trim' (default), 'retain', 'mask', 'lowercase', 'crop' (not with pairAdapters) or 'none'. |
| `kmerHeuristic` | boolean | No | cutadapt's k-mer pre-filter (default true = the real tool). (default: true) |
| `pairAdapters` | boolean | No | cutadapt --pair-adapters: equal numbers of read 1 and read 2 adapters, the i-th pair must match together (best pair by summed score, then fewest summed errors). (default: false) |
| `cut1` | array | No | cutadapt -u values for read 1 (at most two, not both on the same end): positive = from the start, negative = from the end. |
| `cut2` | array | No | cutadapt -U values for read 2. |
| `nextSeqTrim` | integer | No | cutadapt --nextseq-trim cutoff (both reads). |
| `qualityCutoff1` | string | No | cutadapt -q for read 1: 'BACK' or 'FRONT,BACK'. |
| `qualityCutoff2` | string | No | cutadapt -Q for read 2 (default: the same as -q). |
| `qualityBase` | integer | No | cutadapt --quality-base. (default: 33) |
| `length` | integer | No | cutadapt -l: keep the first N bases of every read (negative: the last \|N\|). |
| `trimN` | boolean | No | cutadapt --trim-n: remove flanking N. (default: false) |
| `minLength` | string | No | cutadapt -m: minimum length, 'LEN' (both reads) or 'LEN1:LEN2' (either part may be empty). |
| `maxLength` | string | No | cutadapt -M: maximum length, same notation as minLength. |
| `maxN` | number | No | cutadapt --max-n: a value < 1 is a fraction of the read length, otherwise a count. |
| `maxExpectedErrors` | number | No | cutadapt --max-ee: maximum expected errors. |
| `discardTrimmed` | boolean | No | cutadapt --discard-trimmed. (default: false) |
| `discardUntrimmed` | boolean | No | cutadapt --discard-untrimmed. (default: false) |
| `pairFilter` | string | No | cutadapt --pair-filter: 'any' (default), 'both' or 'first'. |
| `adapterIndex` | boolean | No | cutadapt's adapter index for two or more anchored adapters of a kind (false = --no-index). Omitted: on, as the tool. |
| `output` | string | No | cutadapt -o: output name or demultiplexing template ({name}, or {name1} and {name2}). |
| `pairedOutput` | string | No | cutadapt -p: output name or template of read 2. |
| `untrimmedOutput` | string | No | cutadapt --untrimmed-output. |
| `untrimmedPairedOutput` | string | No | cutadapt --untrimmed-paired-output. |
| `tooShortOutput` | string | No | cutadapt --too-short-output (needs minLength). |
| `tooShortPairedOutput` | string | No | cutadapt --too-short-paired-output. |
| `tooLongOutput` | string | No | cutadapt --too-long-output (needs maxLength). |
| `tooLongPairedOutput` | string | No | cutadapt --too-long-paired-output. |
| `infoFile` | boolean | No | cutadapt --info-file: return its text (read 1 of pairs). |
| `restFile` | boolean | No | cutadapt --rest-file: return its text. |
| `wildcardFile` | boolean | No | cutadapt --wildcard-file: return its text. |
| `cutadapt44Scoring` | boolean | No | Match as cutadapt 4.4 does (leading adapter deletions cost an error but no score; with errorRate >= 1 its k-mer pre-filter lets through reads that 5.x skips); 5.x otherwise. Decides which adapter wins for anchored / non-internal 5' adapters with indels. Default false. |
| `cutadapt44Index` | boolean | No | Build the adapter index as cutadapt 4.4 does (only above five anchored adapters, at most 2 errors, an ambiguous affix goes to the first adapter). Default false. |
| `revcomp` | boolean | No | cutadapt --revcomp (not with pairAdapters): keep the orientation with the higher total adapter score; renamed reads get ' rc' unless rename is used. |
| `polyA` | boolean | No | cutadapt --poly-a. |
| `cutadapt44PolyA` | boolean | No | --poly-a as cutadapt 4.4: no minimum tail length of 3 and read 2 trimmed like read 1. Default false. |
| `prefix` | string | No | cutadapt -x: read name prefix; {name} = adapter name or no_adapter. |
| `suffix` | string | No | cutadapt -y: read name suffix; {name} as for prefix. |
| `rename` | string | No | cutadapt --rename template (not with prefix/suffix): {header} {id} {comment} {cut_prefix} {cut_suffix} {adapter_name} {match_sequence} {rc}; paired input: {rn} and {r1.X}/{r2.X}, no {rc}. \t = tab. |
| `report` | string | No | Return cutadapt's statistics report as reportText: 'full', 'minimal' or 'json' (read_counts, basepair_counts, adapter and poly-A histograms). Omitted: no report. |
| `gcContent` | number | No | cutadapt --gc-content in percent, for the expected counts of the report (default 50). |
| `length2` | integer | No | cutadapt -L: like length, for read 2 only (paired input). Default: the same as length. |
| `lengthTag` | string | No | cutadapt --length-tag TAG, e.g. 'length=': in read names containing TAG, the number after it is replaced by the trimmed length. TAG is used in the regular expression \bTAG[0-9]*\b and, with the length appended, as the replacement template (Python re syntax including `\N{name}`, and group references; as in cutadapt, the replacement template refuses `\N`, so a tag with it fails when a read name holds the tag). |
| `stripSuffix` | array | No | cutadapt --strip-suffix values, removed in order from the end of read names that end with them (an empty value empties the name, as cutadapt). |
| `zeroCap` | boolean | No | cutadapt -z/--zero-cap: quality characters below qualityBase become quality 0 (needs qualities). (default: false) |
| `maxAverageErrorRate` | number | No | cutadapt --max-average-error-rate / --max-aer, between 0 and 1: discard reads whose expected errors divided by length exceed it (ignored without qualities). |
| `discardCasava` | boolean | No | cutadapt --discard-casava: discard reads whose header has ':Y:' after the first space (failed CASAVA filtering). (default: false) |
| `infoFilePaired` | boolean | No | cutadapt --info-file-paired: with infoFile, also return the info file of read 2 (pairedInfoText); paired input only. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `reads1[]` | object | Surviving read 1 records `{name, sequence, quality}`; for `interleaved` input the interleaved output (read 1, read 2, ...). |
| `reads2[]` | object | Surviving read 2 records; `null` for single-end or interleaved input. |
| `counts` | object | `input`, `output`, `withAdapter1`, `withAdapter2`, `tooShort`, `tooLong`, `tooManyN`, `tooManyExpectedErrors`, `discardedTrimmed`, `discardedUntrimmed`, `tooHighAverageErrorRate`, `casavaFiltered` (pairs for paired input; the `read_counts` of cutadapt's JSON report). |
| `files[]` | object | With output / side-output names: every file cutadapt would write, `{path, reads[]}` (empty files included). |
| `infoText` | string | `--info-file` text (with infoFile). |
| `pairedInfoText` | string | `--info-file-paired` text of read 2 (with infoFile and infoFilePaired). |
| `restText` | string | `--rest-file` text (with restFile). |
| `wildcardText` | string | `--wildcard-file` text (with wildcardFile). |
| `reportText` | string | With report: cutadapt's statistics report (full text, minimal two lines, or the statistics part of the JSON report). |


## Errors

| Code | Message |
|------|---------|
| 4001 | reads1 is null |
| 4002 | interleaved together with reads2; read 1/2 count mismatch or odd interleaved list; names of an interleaved pair differ; adapter option not `-a/-g/-b` (read 1) or `-A/-G/-B` (read 2); `--pair-adapters` without pairs, with unequal adapter counts or with `times` > 1; read 2 options for single-end input; more than two `cut` values or two on one end; quality options without qualities; malformed cutadapt adapter notation; output combinations cutadapt refuses ({name} in only one of output / pairedOutput, discardTrimmed or {name1} with pairAdapters when demultiplexing, one-sided paired side outputs, the same name twice, discardUntrimmed together with untrimmedOutput; tooShortOutput without minLength or tooLongOutput without maxLength; maxAverageErrorRate outside (0, 1); negative maxN; zeroCap without qualities; length2 or infoFilePaired for single-end input) |

## Examples

### Example 1: paired reads, adapters on both reads, `--pair-filter=both` (real cutadapt 4.4)

**Tool Call:**
```json
{
  "tool": "trim_read_pairs",
  "arguments": {
    "reads1": [
      {"name": "a/1", "sequence": "ACGTACGTAGATCGGAAGAGC", "quality": "IIIIIIIIIIIIIIIIIIIII"},
      {"name": "b/1", "sequence": "NNNNACGTTTTT", "quality": "IIIIIIIIIIII"}
    ],
    "reads2": [
      {"name": "a/2", "sequence": "GGGTTTAAAC", "quality": "IIIIIIIIII"},
      {"name": "b/2", "sequence": "ACGTACGTA", "quality": "IIIIIIIII"}
    ],
    "adapters1": ["-a AGATCGGAAGAGC"],
    "adapters2": ["-A TTT"],
    "minLength": "5",
    "pairFilter": "both"
  }
}
```

**Response:**
```json
{
  "reads1": [
    {"name": "a/1", "sequence": "ACGTACGT", "quality": "IIIIIIII"},
    {"name": "b/1", "sequence": "NNNNACGTTTTT", "quality": "IIIIIIIIIIII"}
  ],
  "reads2": [
    {"name": "a/2", "sequence": "GGG", "quality": "III"},
    {"name": "b/2", "sequence": "ACGTACGTA", "quality": "IIIIIIIII"}
  ],
  "counts": {"input": 2, "output": 2, "withAdapter1": 1, "withAdapter2": 1, "tooShort": 0, "tooLong": 0, "tooManyN": 0, "tooManyExpectedErrors": 0, "discardedTrimmed": 0, "discardedUntrimmed": 0,
             "tooHighAverageErrorRate": 0, "casavaFiltered": 0}
}
```

With `--pair-filter=any` (the default) pair `a` is dropped as too short (read 2 has 3 bases), with `both` only a pair in which both reads are shorter than 5 is.

## References

- cutadapt 4.4 `cli.py` (`PipelineMaker.make`), `pipeline.py`, `steps.py`, `predicates.py`, `modifiers.py` (read as text from the installed apt package). Oracle: `tools/review/oracles/B10/cutadapt44_paired_oracle.py` (real cutadapt 4.4, 201 runs, outputs and `--json` read counts); test `SequenceAssembler_CutadaptPairedReal_R19d_Tests`.
- cutadapt 5.2 `cli.py`, `modifiers.py`, `predicates.py`, `steps.py`, `expected_errors.h` for `length2`, `lengthTag`, `stripSuffix`, `zeroCap`, `discardCasava`, `maxAverageErrorRate`, `infoFilePaired`. Oracle: `tools/review/oracles/B10/cutadapt_r27b_oracle.py` (600 rows from real cutadapt 4.4).
- [trim_adapters](trim_adapters.md), [quality_trim_reads](quality_trim_reads.md)
