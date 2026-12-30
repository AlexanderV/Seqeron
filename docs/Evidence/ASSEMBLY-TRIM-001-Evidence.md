# Evidence Artifact: ASSEMBLY-TRIM-001

**Test Unit ID:** ASSEMBLY-TRIM-001
**Algorithm:** Quality Trimming (BWA / cutadapt running-sum)
**Date Collected:** 2026-06-13

---

## Online Sources

### Cutadapt — Algorithm details (Quality trimming)

**URL:** https://cutadapt.readthedocs.io/en/stable/algorithms.html
**Accessed:** 2026-06-13 (also cross-checked v1.18: https://cutadapt.readthedocs.io/en/v1.18/algorithms.html)
**Authority rank:** 3 (reference implementation documentation)

**Key Extracted Points:**

1. **Algorithm identity:** "The trimming algorithm implemented in Cutadapt is the same as the one used by BWA", applied to both ends of the read in turn if requested. Retrieved via WebSearch ("cutadapt quality trimming algorithm BWA running sum threshold formula") then WebFetch of the algorithms page.
2. **Core procedure (verbatim):** "Subtract the given cutoff from all qualities; compute partial sums from all indices to the end of the sequence; cut the sequence at the index at which the sum is minimal."
3. **Both ends (verbatim):** "If both ends are to be trimmed, repeat this for the other end."
4. **Intent (verbatim):** "The basic idea is to remove all bases starting from the end of the read whose quality is smaller than the given threshold. This is refined a bit by allowing some good-quality bases among the bad-quality ones."
5. **Worked example (verbatim):** qualities `42, 40, 26, 27, 8, 7, 11, 4, 2, 3`, threshold `10`. After subtracting threshold: `32, 30, 16, 17, -2, -3, 1, -6, -8, -7`. Partial sums from the end: `(70), (38), 8, -8, -25, -23, -20, -21, -15, -7`. "The position of the minimum (-25) is used as the trimming position. Therefore, the read is trimmed to the first four bases, which have quality values 42, 40, 26, 27."

### BWA source — `bwa_trim_read` (bwaseqio.c)

**URL:** https://github.com/lh3/bwa/blob/master/bwaseqio.c (raw: https://raw.githubusercontent.com/lh3/bwa/master/bwaseqio.c)
**Accessed:** 2026-06-13
**Authority rank:** 3 (canonical reference implementation; Heng Li)

**Key Extracted Points:**

1. **Function (verbatim C):**
   ```c
   int bwa_trim_read(int trim_qual, bwa_seq_t *p)
   {
       int s = 0, l, max = 0, max_l = p->len;
       if (trim_qual < 1 || p->qual == 0) return 0;
       for (l = p->len - 1; l >= BWA_MIN_RDLEN; --l) {
           s += trim_qual - (p->qual[l] - 33);
           if (s < 0) break;
           if (s > max) max = s, max_l = l;
       }
       p->clip_len = p->len = max_l;
       return p->full_len - p->len;
   }
   ```
2. **Phred+33 decoding:** quality byte is decoded as `p->qual[l] - 33` (Sanger/Phred+33 ASCII offset).
3. **No-trim guard:** `if (trim_qual < 1 ...) return 0;` — a threshold below 1 disables trimming.
4. **Accumulator:** `s += trim_qual - (qual - 33)` from the 3' end; tracks the argmax position `max_l`; BWA additionally early-breaks when `s < 0` and floors at `BWA_MIN_RDLEN`. The argmax of accumulated `(threshold - q)` from the end is equivalent to cutadapt's argmin of partial sums of `(q - threshold)`.

### BWA source — `BWA_MIN_RDLEN` (bwtaln.h)

**URL:** https://github.com/lh3/bwa/blob/master/bwtaln.h
**Accessed:** 2026-06-13
**Authority rank:** 3

**Key Extracted Points:**

1. **Constant (verbatim):** `#define BWA_MIN_RDLEN 35 // for read trimming`. Retrieved via WebSearch then WebFetch. This is BWA's hard floor on trimmed read length, separate from the running-sum optimum.

### Cock et al. (2010) — Sanger FASTQ format (Phred+33)

**URL:** https://academic.oup.com/nar/article/38/6/1767/3112533 (also PMC/Strathprints PDF mirror)
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed paper, Nucleic Acids Research)

**Key Extracted Points:**

1. **Sanger encoding (verbatim):** "Sanger FASTQ files use ASCII 33–126 to encode PHRED qualities from 0 to 93 (i.e. PHRED scores with an ASCII offset of 33)." Retrieved via WebFetch of the NAR article page.
2. **Phred definition:** PHRED quality score `Q` is defined in terms of the estimated error probability `P` as `Q = -10 · log10(P)` (the standard PHRED definition; the article presents the equation as a figure image). Used only as background; the trimming algorithm operates on integer Phred values directly.

### cutadapt 5.2 source — `qualtrim.pyx` and `cli.py` (opened 2026-11-25, B10 review)

**URL:** https://raw.githubusercontent.com/marcelm/cutadapt/v5.2/src/cutadapt/qualtrim.pyx (fetched with a neutral User-Agent); `cli.py` read from the pip-installed cutadapt 5.2.
**Authority rank:** 3 (reference implementation)

1. `quality_trim_index(qualities, cutoff_front, cutoff_back, base=33)`: 5' loop `s += cutoff_front - (qual[i] - base); if s < 0: break; if s > max_qual: max_qual = s; start = i + 1`; 3' loop the same from the end with `stop = i`; `if start >= stop: start, stop = 0, 0`. Both passes over the full read — matches the implementation line by line (now `SequenceAssembler.QualityTrimIndex`).
2. `parse_cutoffs("5") == (0, 5)`, `parse_cutoffs("6,7") == (6, 7)`: a single `-q` value trims only the 3' end; two values give separate 5'/3' cutoffs.
3. `--quality-base` (default 33) is the ASCII offset; `-m` filter `TooShort.test: len(read) < minimum_length`.
4. BWA `bwaseqio.c` re-fetched (raw.githubusercontent.com/lh3/bwa/master): unchanged (3'-only, `BWA_MIN_RDLEN` floor, `trim_qual < 1` guard).

**Reference numbers (installed cutadapt 5.2, `cutadapt.qualtrim.quality_trim_index`):**

| qualities | front | back | base | (start, stop) |
|---|---|---|---|---|
| `KI;<)(,%#$` | 10 | 10 | 33 | (0, 4) |
| `KI;<)(,%#$` | 0 | 10 | 33 | (0, 4) |
| `$#%,()<;IK` | 10 | 0 | 33 | (6, 10) |
| `$#%,()<;IK` | 10 | 10 | 33 | (6, 10) |
| `5!)I` | 10 | 10 | 33 | (0, 4) |
| `##I##` | 10 | 10 | 33 | (2, 3) |
| `##I##` | 0 | 10 | 33 | (0, 3) |
| `##I##` | 10 | 0 | 33 | (2, 5) |
| `5&&` | 20 | 20 | 33 | (0, 0) |
| `jhZ[GFJCAB` | 10 | 10 | 64 | (0, 4) |
| `jhZ[GFJCAB` | 10 | 0 | 64 | (0, 10) |
| (empty) | 10 | 10 | 33 | (0, 0) |

Random oracle: 5000 reads (Python `random.Random(2026)`, length 0–60, base 33/64, cutoffs −3..45 per end, minLength 0..10, mixed-case sequence) → C# `QualityTrimReads(reads, front, back, minLength, base)` 5000/5000 identical survivors; the 3-argument overload identical on every equal-cutoff Phred+33 case (pre-A8-1 state).

**Round-1 audit A8-1 (WP3): default flipped to 3'-only.** Source opened: cutadapt docs (`-q [5'CUTOFF,]3'CUTOFF`: "If only one cutoff is given, it is used for the 3' end only"; `--quality-cutoff`) and BWA `bwa_trim_read` (3' only). cutadapt 5.2 `quality_trim_index(q, 0, C, 33)` oracle (`tools/review/oracles/B10/trim_cutadapt_oracle.py`): `$#%,()<;IK`/10 → (0,10) (both ends (10,10) → (6,10)); `IIII##`/10 → (0,4); `KI;<)(,%#$`/10 → (0,4); `##I##`/10 → (0,3) (both (2,3)); `5&&`/20 → (0,1) (both (0,0)); `###IIII##`/20 → (0,7) (both (3,7)). The 3-argument overload and MCP `quality_trim_reads` (default `cutoffFront` 0) now equal `-q 0,C`; 20000 random reads (cutoffs −3..44, Phred 0..88): the running-sum formulation used by the fuzz oracle equals cutadapt (0 mismatches) for front = 0 and front = C.

### Core `QualitySequence` (canonical FASTQ quality decoder)

`Seqeron.Genomics.Core/ISequence.cs` `QualitySequence(sequence, qualityString, phredOffset)` decodes Q = ord(c) − offset and rejects a length mismatch or a character outside [offset, 126] (Cock et al. 2010; Biopython `QualityIO`). The trimmer now decodes through it instead of its private `quality[i] - 33` (IO `QualityScoreAnalyzer` is not referenced by the Alignment project).

---

## Documented Corner Cases and Failure Modes

### From Cutadapt / BWA

1. **Threshold disables trimming:** BWA returns 0 (no trim) when `trim_qual < 1`. A threshold of 0 means subtract 0 → all partial sums non-negative → minimum at the end → nothing trimmed.
2. **All-high-quality read:** every `q - threshold ≥ 0`, partial sums are all ≥ 0 and minimal at the last index → no bases removed.
3. **All-low-quality read:** every `q - threshold < 0`, partial sums strictly decreasing toward the front from the 3' side; trimming removes the entire 3' span and (for the 5' pass) the entire 5' span → read may be fully removed.
4. **Good base among bad ones:** a single high-quality base inside a low-quality tail is retained only if the cumulative sum does not reach a new minimum before it — exactly the "refinement" described by cutadapt.

---

## Test Datasets

### Dataset: Cutadapt worked example

**Source:** Cutadapt algorithm docs (verbatim, see Online Sources #5)

| Parameter | Value |
|-----------|-------|
| Qualities (Phred) | 42, 40, 26, 27, 8, 7, 11, 4, 2, 3 |
| Phred+33 ASCII string | `KI;<)(,%#$` |
| Threshold | 10 |
| Partial sums from end (q-cutoff) | (70), (38), 8, -8, -25, -23, -20, -21, -15, -7 |
| Minimum value | -25 (index 4, 0-based) |
| Expected 3' trim result | first 4 bases kept (qualities 42, 40, 26, 27) |

ASCII derivation (Phred+33): 42→`K`, 40→`I`, 26→`;`, 27→`<`, 8→`)`, 7→`(`, 11→`,`, 4→`%`, 2→`#`, 3→`$`.

---

## Assumptions

1. **ASSUMPTION: 5'/3' both-end pass order.** Cutadapt trims both ends "in turn"; the exact order (5' first vs 3' first) is not numerically significant because the two passes operate on disjoint ends of the surviving window. We implement 3'-end trim then 5'-end trim on the remaining window. This does not change which bases survive for the published example (a pure 3' case) and is consistent with cutadapt's "repeat for the other end" wording.
2. **ASSUMPTION: `minLength` filter semantics.** The Test Unit signature includes `minLength`; BWA/cutadapt's running-sum core does not itself define a minimum-length drop, but read filtering by minimum length after trimming is standard (cutadapt `--minimum-length`). Reads whose trimmed length `< minLength` are dropped from the output. This is a documented downstream filter, not part of the running-sum optimum.

---

## Recommendations for Test Coverage

1. **MUST Test:** Cutadapt worked example — qualities `KI;<)(,%#$` (Phred 42,40,26,27,8,7,11,4,2,3), threshold 10 → trimmed to first 4 bases. — Evidence: Cutadapt algorithm docs (Online Sources #5).
2. **MUST Test:** Phred+33 decoding — `q = ASCII - 33` per Cock et al. (2010). — Evidence: Cock et al. 2010.
3. **MUST Test:** All-high-quality read → unchanged. — Evidence: partial-sum minimum at end (cutadapt core).
4. **MUST Test:** All-low-quality read → dropped (length 0 < minLength). — Evidence: cutadapt core + min-length filter.
5. **SHOULD Test:** 5'-end trimming (low-quality prefix). — Rationale: cutadapt "repeat for the other end".
6. **SHOULD Test:** `minLength` filter drops short survivors; keeps survivors ≥ minLength. — Rationale: standard min-length filter.
7. **SHOULD Test:** threshold ≤ 0 disables trimming (BWA `trim_qual < 1`). — Rationale: BWA guard.
8. **COULD Test:** "good base among bad ones" retention behaviour. — Rationale: cutadapt refinement note.
9. **COULD Test:** empty / null inputs and empty quality string. — Rationale: defensive contract.

---

## References

1. Marcel, M. (Cutadapt project). 2024. Algorithm details — Cutadapt documentation. https://cutadapt.readthedocs.io/en/stable/algorithms.html
2. Li, H. BWA source: `bwa_trim_read` in bwaseqio.c. https://github.com/lh3/bwa/blob/master/bwaseqio.c ; `BWA_MIN_RDLEN` in bwtaln.h. https://github.com/lh3/bwa/blob/master/bwtaln.h
3. Cock, P.J.A., Fields, C.J., Goto, N., Heuer, M.L., Rice, P.M. (2010). The Sanger FASTQ file format for sequences with quality scores, and the Solexa/Illumina FASTQ variants. Nucleic Acids Research 38(6):1767–1771. https://doi.org/10.1093/nar/gkp1137

---

## Change History

- **2026-06-13**: Initial documentation.
- **2026-11-25**: B10 review — cutadapt 5.2 source/oracle added; separate 5'/3' cutoffs, Phred offset, canonical decoding/validation.

## R1-WP4 addendum (2026-11-25): BWA `BWA_MIN_RDLEN` floor (A8-2)

Sources re-opened: lh3/bwa `bwaseqio.c` `bwa_trim_read` (`for (l = p->len - 1; l >= BWA_MIN_RDLEN; --l) { s += trim_qual - (p->qual[l] - 33); if (s < 0) break; if (s > max) max = s, max_l = l; } p->clip_len = p->len = max_l;`, guard `trim_qual < 1 || p->qual == 0` returns 0) and `bwtaln.h` line 23 `#define BWA_MIN_RDLEN 35 // for read trimming` (0.7.5 and master). The scan never reaches indexes below 35, so BWA keeps at least min(35, len) bases and 5' bases are never trimmed.

Implemented as the opt-in `bwaMinLength` of `QualityTrimIndex` (3' scan `i >= bwaMinLength`) and of the five-argument `QualityTrimReads`; `SequenceAssembler.BwaMinReadLength` = 35; default 0 = cutadapt (the A8-1 default unchanged). The three-argument overload deliberately has no such parameter (a fourth int would silently re-bind existing `(reads, cutoffFront, cutoffBack, minLength)` calls).

Reference numbers (verbatim `bwa_trim_read`): 30 x Q40 + 20 x Q2, cutoff 20 -> BWA length 35 (cutadapt 30); 20 x Q2 -> 20 (BWA, loop empty) vs 0 (cutadapt); 40 x Q40 + 3 x Q2 + 2 x Q40 + 10 x Q2 -> 40; 35 x Q40 + 5 x Q2 -> 35.

Harness: `tools/review/oracles/B10/wp4_oracle.py OUT.json 1500 SEED` writes cases with the expected values; a small console project (project references to Seqeron.Genomics.Alignment/Chromosome, scratch only) runs the C# side on the same JSON and `compare_wp4.py` compares. Seeds 20261125, 7, 8, 9, 10, 11, 12 (~7125 cases each: 1500 DBG, 375 CORRECT, 1500 STATS/GAPS, 1500 auN/auNG, 1500 BWA trim, 750 scaffold): all identical.

## R1-WP7 addendum (2026-12-02): `--nextseq-trim`, `--poly-a`, qualities returned, encoding detection (A8-3, A8-5, A8-4)

Sources opened: cutadapt v5.2 `src/cutadapt/qualtrim.pyx` (raw.githubusercontent.com; `nextseq_trim_index`: "counts qualities belonging to 'G' bases as being equal to cutoff - 1", loop `s += cutoff - q; if s < 0: break; if s > max_qual: max_i = i`, returns `max_i` initialised to `len`; `poly_a_trim_index`: +1 / -2, `errors * 5 <= n - i`, "Poly-A tails shorter than 3 are ignored", revcomp variant for poly-T heads) and the installed pip cutadapt 5.2 `cli.py` (modifier order: `NextseqQualityTrimmer`, `QualityTrimmer`, adapters, `PolyATrimmer` (read 2 of a pair uses `revcomp=True`)) and `modifiers.py` (`read[:stop]` keeps qualities in step). Cock et al. 2010 ranges for the encoding rule (the Seqeron IO canonical `QualityScoreAnalyzer.DetectEncoding`, B20-owned; called, not changed; cutadapt has no detection and requires `--quality-base`).

Reference numbers (cutadapt 5.2 functions): `nextseq_trim_index("ACGTACGTGGGGGG", Q40*14, 20)` = 8 (quality_trim_index leaves it whole); `...AAAAAA` = 14; `"GGGG"` = 0, `"gggg"` = 4 (upper-case compare); `poly_a_trim_index`: `ACGTAAAAAA` 4, `ACGTAA` 6 (<3 ignored), `ACGTAAAAAAAAAACGAAAAA` 4 (mismatches tolerated), `CAAAAAAAAAAAAAAAAAAT` 1; revcomp `TTTTACGT` 4, `TTTTTTTTTTGTTTTACGT` 15, `TTACGT` 0. Oracle `tools/review/oracles/B10/trim_nextseq_polya_oracle.py`: 20 000 random reads, 60 000 index checks of an independent re-implementation against the cutadapt functions, 0 mismatches; the same script writes the 600-row pipeline corpus `TestData/Trim/cutadapt_trim_pipeline.tsv` (nextseq/front/back/offset 33|64/-m/poly-A/poly-T, expected sequence and quality), asserted by `TrimReads_MatchesCutadaptPipelineOracle_600Reads`.

Design: no private copy of the detector. Alignment cannot reference IO, but `Seqeron.Mcp.Alignment` already does, so the wrapper calls `QualityScoreAnalyzer.DetectEncoding(IEnumerable<string>)` when `phredOffset` is null and passes the offset to the core. Consequence of calling the canonical detector unchanged: input confined to ASCII 64-74 (e.g. a read of only `I`) is ambiguous and its `PARSE-FASTQ-001` policy gate throws in Strict mode; the previous silent default of 33 now needs `phredOffset: 33` (existing MCP tests updated; Permissive mode returns 33).

Tests: see the TestSpec addendum (core class `SequenceAssembler_ReadTrim_NextSeqPolyA_Tests`, 25 cases; MCP `QualityTrimReadsTests` 3 new).

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

New wrappers `quality_trim_index`, `nextseq_trim_index`, `poly_a_trim_index` (docs/mcp/tools/alignment) delegate to `SequenceAssembler.QualityTrimIndex` / `NextSeqTrimIndex` / `PolyATrimIndex`; no new algorithm and no new source. Values asserted through the wrappers are the cutadapt 5.2 values already recorded above: Phred 42,40,26,27,8,7,11,4,2,3 with cutoff 10 -> keep [0, 4); the reversed read with cutoffs (10, 0) -> (6, 10); `nextseq_trim_index("ACGTACGTGGGGGG", Q40*14, 20)` = 8; `poly_a_trim_index("ACGTAAAAAA")` = 4, revcomp `TTTTACGT` = 4 (oracles `trim_cutadapt_oracle.py`, `trim_nextseq_polya_oracle.py`). Wrapper validation (not core): Phred scores must be 0-255, `sequence`/`phredScores` equal length.


## R3-WP2 addendum — F345 (A20-9) — `QualityTrimReads(reads, minQuality, minLength)` defaults 20/50 -> 0/0

cutadapt `src/cutadapt/cli.py`: `-q/--quality-cutoff` `default=None` (off) and `-m/--minimum-length` `default=None` (no filter) (opened at raw.githubusercontent.com/marcelm/cutadapt/main). The 20/50 defaults were unsourced; decision: both 0 (0 = off, a cutoff < 1 disables trimming). MCP `quality_trim_reads` minQuality/minLength 0/0.


## R3-WP5 addendum (2026-12-04): cutadapt adapter trimming (F420)

Sources opened as TEXT (raw.githubusercontent.com/marcelm/cutadapt, neutral User-Agent, never built or run; the oracle is an independent Python transcription written for this WP): `src/cutadapt/_align.pyx` (`Aligner.__cinit__`/`locate` — column DP with cost, score (+1/-1/-2) and origin, Ukkonen cut-off `k = int(max_error_rate * m)`, first-column initialisation per flag combination, `best` update rule `(best.cost == m+n+1) or (origin <= best.origin + m//2 and score > best.score) or (length > best_length and score > best.score)` in the stop-in-query branch and in the last-column scan, where the comparison uses the stale local `origin`; `PrefixComparer`/`SuffixComparer`), `src/cutadapt/_match_tables.py` (ACGT / IUPAC / upper tables, `N` = A|C|G|T+0x80 so it also matches non-ACGT read bytes), `adapters.py` (`SingleAdapter.__init__`: upper-case, `U`→`T`, `I`→`N`, `max_errors >= 1` → `/ (len - count N)`, `min_overlap = min(min_overlap, len)`, IUPAC check, non-wildcard shortcut for ACGT-only adapters; `Where` flag table; `Front/Back/Anywhere/NonInternal*/Prefix/Suffix/Rightmost*` `match_to`; `MultipleAdapters.match_to` = highest score, then fewer errors, first wins ties), `modifiers.py` (`AdapterCutter.match_and_trim`, `--times` rounds), `parser.py` (`_parse_restrictions`, the rejection of `min_overlap` for anchored adapters, `rightmost` only for regular adapters), `cli.py` (`-e` default 0.1, `-O` default 3 and "The overlap must be at least 1", `-n` default 1, `--no-indels`, `--match-read-wildcards`, `-N`), `doc/guide.rst` (Regular 3'/5', Anchored, Non-internal, 5' or 3' (`-b`), Multiple occurrences (leftmost), Error tolerance, N wildcards, Minimum overlap, Multiple adapters, `--times`).

Reference numbers (locked in `SequenceAssembler_AdapterTrimming_Tests`): all 30 reads printed in the guide give the printed trimmed read (`mysequenceADAP` → `mysequence`; `mysequenceADAP` with `ADAPTER$` unchanged; `somethingelseADAPTERmysequence` with `XADAPTER` unchanged; `MADAPTER` with `-b` → `M`; `cccccADAPTERgggggADAPTERttttt` → `ccccc` (3') / `gggggADAPTERttttt` (5'); `ADAPTERADAPTERADAPTERmysequence` with `-g ^ADAPTER -n 5` → `mysequence`); `ADAPTE` / `BADAPTERsomething` are found by an anchored adapter with indels and not with `--no-indels`; the 8-base 1-error match (0.125) is rejected at `-e 0.1` and the 10-base one (0.1) accepted; the `ACGTACNNNNNNNNGTACGT` rule (12 non-N bases, 1 error allowed, 2 rejected); minimum overlap 3 rejects a 2-base partial adapter. 600 generated rows (`adapter_trim_oracle.jsonl.gz`: all seven adapter types, rightmost, per-adapter error/overlap overrides, `-e` counts, `--times` up to 3, no-indels, `-N`, read wildcards, IUPAC adapters, N and IUPAC read bases, lower case; 218 rows with at least one match, 16 with several rounds) give identical trimmed read and identical (adapter, read interval, adapter interval, score, errors) per round.

Environment note: the transcription could NOT be cross-checked against the pre-installed cutadapt 5.2 package — executing the installed package was refused by the sandbox classifier — so the locked guide examples and the line-for-line transcription are the oracle; no real-binary parity claim is made (hand-off: run the corpus through `cutadapt --action=trim` on a machine where that is allowed). Not implemented: see `Quality_Trimming.md` ("Not implemented (adapters)").


## R3-WP9 addendum (2026-12-04): linked adapters, `--revcomp`, `--action`, adapter notation / FASTA lists (F441-F443)

Sources opened as TEXT (raw.githubusercontent.com/marcelm/cutadapt and marcelm/dnaio, neutral User-Agent, never built or run; oracle = independent Python transcription): cutadapt `src/cutadapt/parser.py` (`parse_search_parameters`, `expand_braces`, `_normalize_ellipsis`, `AdapterSpecification.parse/_parse_restrictions`, `make_adapters_from_one_specification` incl. `file:` / `^file:` / `file$:`, `make_adapter`, `_make_linked_adapter` (required rules: `-g` both, `-a` the anchored ones, `required`/`optional` override, `anywhere` not accepted), `_make_not_linked_adapter` (`force_anywhere` only for regular 5'/3'), `read_adapters_fasta`), `adapters.py` (`SingleMatch`/`RemoveBeforeMatch`/`RemoveAfterMatch` `remainder_interval`/`retained_adapter_interval`/`trimmed`, `LinkedMatch`, `LinkedAdapter.match_to`, `MultipleAdapters.match_to`, `remainder`), `modifiers.py` (`AdapterCutter.match_and_trim` + `trim_but_retain_adapter`/`masked_read`/`lowercased_read`/`cropped_read`, `ReverseComplementer`), `cli.py` (`--action` choices, `--revcomp`, `--discard-trimmed/--discard-untrimmed` wiring), `predicates.py` (`IsTrimmed`/`IsUntrimmed`), `steps.py` (`SingleEndFilter`), `doc/guide.rst` (linked adapters, `--action`, searching reverse complements, adapter files, search parameters), dnaio `_core.pyx` `SequenceRecord.reverse_complement` and `_conversions.h` `NUCLEOTIDE_COMPLEMENTS` (A<->T, C<->G, R<->Y, K<->M, B<->V, D<->H, U->A, N/S/W fixed, case kept).

Findings: (a) R3-WP5 `--action=none` stopped after the first round; `match_and_trim` keeps searching the trimmed copy for all `times` rounds also for `None` and reports every match (fixed). (b) `crop` on a linked match raises in cutadapt (`LinkedMatch` has no `rstart`), guide.rst: "Linked adapters do not work in combination with `--action=mask` and `--action=crop`" - `crop` is rejected when a linked adapter matches; `mask` works in the source through `remainder()` and is implemented per the source (documented deviation from the guide sentence). (c) The guide's linked example uses the literal adapter `FIRST`; `SingleAdapter.__init__` replaces `I` by `N`, so with `-N` the literal example does not match - the oracle proves this and the locked reads use `FARST`. (d) `--discard-trimmed/--discard-untrimmed/--untrimmed-output` are `predicates.IsTrimmed/IsUntrimmed` + `SingleEndFilter` (cli.py), not part of `AdapterCutter`: out of scope; the per-read `Matches` list is the information they use.

Reference numbers (oracle `tools/review/oracles/B10/adapter_trim_oracle.py`, `selftest` + `gen2`): guide linked example `-a ^FARST...SECOND` on `FARSTmysequenceSECONDextrabases`, `FARSTmysequenceSEC`, `FARSTmyseque`, `anotherreadSECOND` -> `mysequence`, `mysequence`, `myseque`, `anotherreadSECOND`; action values on `mysequenceADAPTERsomething` (`-a ADAPTER -N`): trim `mysequence`, retain `mysequenceADAPTER`, mask `mysequence`+16xN, lowercase `MYSEQUENCEadaptersomething`, crop `ADAPTER`, none unchanged; 520 generated cases (`TestData/Assembly/adapter_trim_oracle_r3wp9.jsonl.gz`: notation incl. names/parameters/braces/ellipsis/FASTA lists, linked, all six actions, `times` 1-3, revcomp, IUPAC/N/lower-case reads, 4 rejected inputs) - 220 with a match, 105 with a linked match, 51 reverse-complemented; C# output identical on all (sequence, rc flag, match count, adapter index, score, errors, read/adapter intervals, linked parts).

Environment note (unchanged): the transcription could not be run against the installed cutadapt package (executing it is refused by the sandbox classifier), so no real-binary parity is claimed beyond the source transcription and the locked guide values.

## R4-WP3 addendum (2026-12-05): ASCII folds and `find_adapter_match` (A21-19, A21-21; F492, F493)

`SequenceAssembler.AdapterTrimming.cs` used `char.ToUpperInvariant`/`ToLowerInvariant` on read and adapter characters (6 sites): U+017F 'ſ' read as 'S' (an accepted IUPAC adapter symbol) and U+212A Kelvin sign as 'k'. Adapter symbols are IUPAC letters, and the library rejects non-ASCII reads, so a non-ASCII adapter character is an error, not S/K (no cutadapt source was executed or re-opened for this; the decision follows the IUPAC alphabet, not cutadapt's Python `str.upper`). Now `SequenceCase.ToUpperAscii`/`ToLowerAscii` (new additive string overload `ToLowerAscii(string)`). Tests `SequenceAssembler_NonAsciiFold_R4WP3_Tests`: adapter `ACGT` + 'ſ'/Kelvin is rejected (old: accepted as S/K), `--action=lowercase` stays ASCII (`ACGTGattcc`). MCP `find_adapter_match` (thin wrapper of `FindAdapterMatch`, shares the adapter notation of `trim_adapters`): full-occurrence read `ACGTACGTAGATCGGAAGAGC` / `AGATCGGAAGAGC` gives read 8..21, 0 errors.

## R10-WP12 addendum (2026-12-15): `ReadAdaptersFasta` vs the real cutadapt reader (A22-10; F911)

Sources opened: installed cutadapt 5.2 `parser.py read_adapters_fasta` (name = first whitespace word of the header or None) and dnaio 1.2.5 `readers.py FastaReader.__iter__` (text mode: universal newlines, `line.strip()`, blank lines skipped, lines starting with `#` skipped anywhere, `>` header, sequence lines appended, `FastaFormatError` for data before the first header).
Oracle `tools/review/oracles/B10/adapters_fasta_oracle.py` (300 generated texts, 288 parsed, 12 `FastaFormatError`). Defect found: the library split on `\n` only (a lone `\r` is a dnaio line break), took `StartsWith('>')` on the unstripped line (an indented header line is a header in dnaio) and rejected a leading `# comment` line (dnaio skips it). Fixed in `SequenceAssembler.ReadAdaptersFasta`; all 300 cases now equal.


## R10-WP11 (2026-12-15): real bwa 0.7.17 `aln -q` trimming (F902)

Distro package bwa 0.7.17-7. 300 exact-copy reads (50-150 bases) of a 4-kb reference with flat, decaying, dipping and noisy quality profiles: `bwa aln -q Q` then `bwa samse` reports the trimmed read as the aligned part (`<n>M<m>S`); the aligned length (trimmed length) equals `QualityTrimReads(reads, 0, Q, 0, 33, BwaMinReadLength)` on 300/300 reads for each of Q = 10, 20, 30 (900/900), including the 35-base floor. (This also exercises the cutadapt running-sum rule that the C# method shares.)

## R17-WP6 (2026-12-21): real cutadapt 4.4 parity (A23-7, F1362-F1365)

Oracle: the distro package `cutadapt 4.4-1build2` (+ `python3-dnaio 1.2.0-2build1`), installed with `apt-get install` (user-approved), run as `/usr/bin/python3.12 -I -m cutadapt` (the pip 5.2 copy under python3.13 is not used). Nothing was downloaded or built. Generator `tools/review/oracles/B10/cutadapt44_real_oracle.py` (`adapters` / `quality`), frozen corpora `cutadapt44_real_adapters.jsonl.gz` (400 option sets x 12 reads: -a/-g/-b, `ADAPTERX`, `ADAPTER$`, `XADAPTER`, `^ADAPTER`, linked, two-adapter lists, `;e=`, -e rate / count, -O, -n 1-3, --no-indels, -N, --match-read-wildcards, --action trim/retain/mask/lowercase/none, --revcomp, N / IUPAC / lower-case reads; the tool's output FASTQ and `--info-file` rows) and `cutadapt44_real_quality.jsonl.gz` (150 option sets x 25 reads: -q f,b, --nextseq-trim, --poly-a, -m, --quality-base 33/64). Test `SequenceAssembler_Cutadapt44Real_Tests` (sequence, reverse-complement flag, number of rounds, per round errors / read start / read stop / adapter number).

4.4 vs 5.2, from the cutadapt `CHANGES.rst` of v5.2 (read as text) and a diff of the installed 4.4 sources against v5.2 (`kmer_heuristic.py` identical; `_align.pyx` first-column deletion score / cost initialisation fixed in v4.9, issue 784; `qualtrim.pyx`): v4.5 poly-A tails shorter than 3 are no longer removed and `--poly-a` on R2 trims a poly-T head; v4.6 `--revcomp` with paired-end; v4.9 `--action=crop`, `-L`, a too long minimum overlap is clamped to the adapter length, anchored 5' matrix fix; v5.0 ambiguous demultiplexing matches; v5.2 `rightmost`. Options absent in 4.4 (crop, rightmost, min-overlap clamp) have no real-binary row.

Findings: (a) F1362 - cutadapt's k-mer pre-filter was documented as a harmless speed-up ("only skips alignments that cannot match") and not ported. It is not exact: the aligner accepts, and the real tool does not report, (1) a read that lies completely inside a `-b` adapter (`-b GCACGAATGACACGTTCCTC -O 1 -n 3` on `GCACGAATGACACGTTCCTCGAGCACGAATGACACGTTCCTC`: real output `GA` after the second round, port `` - the third round matched the 2-base read `GA` inside the adapter, 4.4 rejects it because no required k-mer is searched there) and (2) a `-g XGCCCCCAATGGCTGG -e 1 -O 8` match with a 1-base insertion at the 5' end (the second chunk `ATGGCTGG` ends one base beyond its search window `[0, 15)`). Without the filter 4 of 4800 reads differed; with the port of `kmer_heuristic.py` (`create_positions_and_kmers`, `remove_redundant_kmers`, `KmerFinder.kmers_present` incl. the IUPAC match tables, `MockKmerFinder` for anchored adapters without indels and for k-mers longer than 64) 0 differ. The heuristic file is byte-identical in 4.4 and 5.2, so the behaviour holds for 5.2. New default `kmerHeuristic = true` on `TrimAdapters` / `FindAdapterMatch` (+ MCP `trim_adapters`, `find_adapter_match`); `false` = the plain aligner. (b) F1363 - the adapter cutter (aligner, `MultipleAdapters`, `--times`, actions, `--revcomp`, linked adapters, IUPAC / N handling, per-round coordinates) agrees with cutadapt 4.4 on all 4800 reads (3-adapter ties, rates, indel / no-indel, wildcard modes); no defect. (c) F1364 - quality pipeline: `-q`, `--nextseq-trim`, `-m`, `--quality-base 64` agree on all 3750 reads; `--poly-a` differs exactly by the documented v4.5 rule (115 reads: 4.4 also removes a 1-2 base tail `A`/`AA`; the port is the 5.2 behaviour; the test accepts exactly that difference and nothing else). (d) F1365 - paired-end cutadapt (`-A/-G/-B`, `--pair-filter`, `--pair-adapters`, `--interleaved`), `-M`, `--max-n`, `--discard-trimmed/--discard-untrimmed` are not implemented in the port (BLOCKED = not DOABLE in this WP, see TestSpec); `Matches`/`TrimReads` expose what the filters need.


## R19d (2026-12-21): paired-end cutadapt pipeline and `seqtk trimfq` against the real tools (F1365, F1700-F1729)

**Sources actually opened.** The text of the installed apt package cutadapt 4.4-1build2 (`/usr/lib/python3/dist-packages/cutadapt`: `cli.py` `PipelineMaker.make`, `make_unconditional_cutters`, `make_quality_trimmers`, `make_adapter_cutter`, `check_arguments`, `determine_paired`; `pipeline.py` `Pipeline._set_output`, `PairedEndPipeline`; `steps.py` `PairedEndFilter`, `PairedSingleEndStep`; `predicates.py`; `modifiers.py` `UnconditionalCutter`, `PairedAdapterCutter`, `PairedEndModifierWrapper`, `AdapterCutter.match_and_trim`) and the `--json` report schema. The apt binaries cutadapt 4.4 (`/usr/bin/python3.12 -I -m cutadapt`) and seqtk 1.4 were run; nothing was downloaded, built or fetched. seqtk's source text was not opened: its rules were derived from the binary (below) and are locked by 4500 reads.

**F1365 - paired-end cutadapt (implemented, verified).** `RunCutadaptPipeline` (`SequenceAssembler.CutadaptPipeline.cs`; MCP `trim_read_pairs`): `-u/-U`, `--nextseq-trim`, `-q/-Q`, `-a/-g/-b` for read 1 and `-A/-G/-B` for read 2, `--pair-adapters`, `-l`, `--trim-n`, then `-m`, `-M`, `--max-n`, `--max-ee`, `--discard-trimmed`, `--discard-untrimmed` with `--pair-filter any|both|first`, the `--interleaved` pairing (`DeinterleaveReads` / `InterleaveReads`). Oracle `tools/review/oracles/B10/cutadapt44_paired_oracle.py` (seed 1365): 201 real runs x 25 read pairs, every run with the output records and the `--json` `read_counts`. Per feature (pairs): -A 500, -G 500, -B 500, --pair-filter 525, --pair-adapters 500, --interleaved 500, -M 500, --max-n 500, --discard-* 500, combined pipeline 500. **Result: 0 differences** in the output pairs (name, sequence, quality) and in the counts (input, output, read1/read2_with_adapter, too_short, too_long, too_many_n, too_many_expected_errors, discard_trimmed, discard_untrimmed) over all runs. The only difference found while building the oracle is a version delta: the 5.x adapter parameter `;rightmost` is accepted but ignored by 4.4 for `-G` (1 pair of 5000 differed); the case is not in the corpus.
Findings while porting (all numerically locked by the corpus): `-Q` defaults to a copy of the `-q` trimmer for read 2 (`-Q 0` switches it off); with adapters for only one read `--discard-untrimmed` uses the `both` mode (`override_untrimmed_pair_filter`), `--discard-trimmed` does not; `-m LEN` applies to both reads, `-m LEN1:LEN2` per read and an empty part disables that read's filter; `--max-n < 1` is a fraction of the read length (a read of length 0 never fails); `--pair-adapters` counts a pair as trimmed on both reads and chooses the pair by summed score, then fewest summed errors; the filters fire in the order -m, -M, --max-n, --max-ee, --discard-trimmed, --discard-untrimmed and the first one consumes the pair (so each pair is counted once).

**F1700-F1709 - seqtk trimfq (new `TrimFastqPhred`, `PhredTrimIndex`).** Oracle `tools/review/oracles/B10/seqtk_trimfq_oracle.py` (seed 1904): 45 option sets (default; `-q` 0.0001..0.9, 0; `-l` 0..200; `-q`x`-l` grid; `-b/-e/-L` alone and combined; FASTA input with `-b/-e/-L`) x 100 reads of 0-150 bases with nine quality profiles (flat, degrading, noisy, Q0-Q3 only, Q38-Q60, mixed): 4500 reads, **0 differences** with the final rules. Derivation from the binary: (1) with the plain Mott running sum `s += q - 10^(-Q/10)` all reads matched at `-q 0.05` but 200 of 500 differed at `-q 0.3`; a bisection of the keep/cut threshold on `Q char Q` reads gave p = 0.5012 for Q0, Q1, Q2 and Q3 and p = 10^(-Q/10) from Q4 up (no ceiling up to Q93): quality characters below Q3 are scored as Q3; (2) a segment shorter than `-l` is replaced by the window of exactly `-l` bases with the largest sum of raw quality characters (first on ties; 557 of 559 cases, the two exceptions had an empty segment), and an empty segment gives the first `-l` bases; (3) a read not longer than `-l` is kept whole; (4) `-b` non-zero, `-e` non-zero or `-L` non-zero switch the quality rule off (seqtk usage text), `-b` cuts from the left, `-e` from the right, `-L` keeps at most that many bases of what is left, and `beg >= end` writes an empty read; FASTA input has only this mode. MCP: `quality_trim_reads` `method = "seqtk_trimfq"`.

**Duplication removed / reuse.** The pipeline calls `QualityTrimIndex`, `NextSeqTrimIndex`, `CompileAdapters`, `RunRoundsWithInterval` (the former `RunRounds` body, which now also returns the kept read interval so the quality string is cut identically), `ParseAdapters`; no adapter or quality code was copied.

### R16-WP19 (C3): oracle numbers for the MCP value tests

Sources opened: none new (existing oracles re-run). Script `tools/review/oracles/B10/mcp_value_oracle_r22a.py`: multik contigs from `multik_oracle.multik`; MinHash Jaccard / distance from `minhash_assembly_oracle.py` (k = 15, s = 100: 47/100, 0.47, 0.029809186967248835; k = 11, s = 50: 24/50, 0.48, 0.039351280208752615); GenomeScope alpha_j from `genomescope_models.py`; cutadapt 5.2 `nextseq_trim_index`. Pasted into `McpValueTestsR22a` of both MCP test projects.

## R25b addendum: demultiplexing, side outputs, adapter index (F2340-F2343)

Sources opened (text of the installed apt package cutadapt 4.4-1build2): `cutadapt/cli.py` (`open_output_files`, `open_demultiplex_out`, `open_combinatorial_out`, `determine_demultiplex_mode`, `PipelineMaker`), `pipeline.py`, `steps.py`, `modifiers.py` (`AdapterCutter._regroup_into_indexed_adapters`, `PairedAdapterCutter`), `adapters.py` (`IndexedAdapters`, `get_info_records`, `rest`, `wildcards`, `_generate_adapter_name`), `_align.pyx` (`edit_environment`, `hamming_sphere`).

Oracle: `tools/review/oracles/B10/cutadapt44_demux_oracle.py 251 330` (real `/usr/bin/python3.12 -I -m cutadapt`), frozen `TestData/Assembly/cutadapt44_demux_real_oracle.jsonl.gz`.

Reference numbers: adapter index vs `--no-index` on 20 sets of 8 barcodes x 500 reads: 1001 of 10000 info-file lines differ (31-76 per set), so the index is not a speed-up. 330 runs (30 refused by cutadapt), every output file, info / rest / wildcard text and `--json` read count equal in the port. cutadapt 4.4 defect found: `--json` with `{name1}/{name2}` and `--discard-untrimmed` dies with `AssertionError` (`report.py as_json`: dropped pairs are not counted); those rows were run without `--json`. Version difference found (F2344): `_align.pyx` 4.4 scores the first DP column 0, 5.2 scores it `i * DELETION_SCORE` (`Aligner('GGAT', 0.3, flags=8).locate('GATTGCT')`: 4.4 score 3, 5.2 score 1); 5 of 330 rows depend on it; opt-in `Cutadapt44Scoring`.

## R26b addendum: default adapter index, report, rename, prefix/suffix, poly-A, revcomp (F2450-F2454)

Sources opened as text, nothing built or run from them: cutadapt 5.2 `modifiers.py`, `adapters.py` (`AdapterIndex`, `*AdapterStatistics`, `EndStatistics`), `report.py`, `statistics.py`, `steps.py`, `cli.py`, `tokenizer.py`, `parser.py`; `CHANGES.rst`, `_align.pyx`, `qualtrim.pyx`, `info.pyx`, `expected_errors.h` (raw.githubusercontent.com, tag v5.2); dnaio 1.2.5 `_core.pyx` (`record_names_match`); the installed apt cutadapt 4.4 text for the differences.

Index (cutadapt 5.0 changelog, PR 827, and 5.2 `AdapterCutter`): indexed from two anchored adapters of a kind (4.4: more than five), at most three errors (4.4: two), ambiguous affixes removed (4.4: first adapter). The R25b port had the 4.4 rules although the port's reference is 5.2.

Oracles (both run the distro package, `/usr/bin/python3.12 -I`):
- `cutadapt44_report_oracle.py 2601 600` -> `TestData/Assembly/cutadapt44_report_real_oracle.jsonl.gz` (real 4.4, unpatched): every output file, info file, report text, minimal report, `--json` statistics equal.
- `cutadapt52_index_oracle.py 2602 400` -> `TestData/Assembly/cutadapt52_index_oracle.jsonl.gz`: 4.4 with the three 5.2 index rules monkeypatched (a transcription of those rules; aligner, environments and pipeline are the package's). All 400 equal.

Not run against a 5.2 binary (no distro package): the 5.2-only paths (poly-A histogram and minimum length, paired `--revcomp`, `{comment}` alone) are locked with values derived from the 5.2 sources.

Defects found by these oracles and fixed: `--trim-n` also removed lower-case `n` (`NEndTrimmer` is `^N+` / `N+$`); index lookup with several lengths returned a match of score -1 (`if best_m == -1: return None`); 4.4 scoring option still advanced the first DP row's score; `DeinterleaveReads` compared names with another rule than dnaio `record_names_match`; two-file paired input was not name-checked.

## R27b addendum: remaining read-processing options (F2550-F2557)

Sources opened as text, nothing built or run from them (raw.githubusercontent.com, tag v5.2): `cli.py` (`get_argument_parser`, `make_pipeline_from_args`, `make_shortener`, `modifiers_applying_to_both_ends_if_paired`, `determine_paired`), `modifiers.py` (`LengthTagModifier`, `SuffixRemover`, `ZeroCapper`, `Shortener`, `PairedReverseComplementer`), `predicates.py` (`TooHighAverageErrorRate`, `CasavaFiltered`), `steps.py` (`InfoFileWriter`, `PairedInfoFileWriter`), `report.py` (`FILTERS`), `qualtrim.pyx`, `expected_errors.h`; installed apt cutadapt 4.4 text for comparison.

Oracle `cutadapt_r27b_oracle.py 2550 600` -> `TestData/Assembly/cutadapt_r27b_real_oracle.jsonl.gz` (distro cutadapt 4.4, `/usr/bin/python3.12 -I`):
- 300 direct real runs (`--length-tag`, `--strip-suffix`, `-z`, `--discard-casava`; with trimming, quality trimming, `-x/-y`, filters): records, info file and `--json` filter counts equal.
- 100 `-L` rows: 4.4 has no `-L`; reference = two single-end runs with their own `-l`.
- 100 `--info-file-paired` rows: read 1 info from the paired run, read 2 info from a single-end run of read 2 with the same adapter.
- 100 `--max-aer` rows: 4.4 has no `--max-aer`; reference = real run without the filter plus a transcription of the predicate and of the four-accumulator sum; 24 rows with a single read length are additionally checked against real `--max-ee` (= rate x length).

Not run against a 5.2 binary (no distro package).

Numbers: ten Q10 bases: four-accumulator sum 1.0 (left-to-right 0.9999999999999999); `--quality-base 64 -q 10` on qualities `hh;;` (`;` = -5) keeps 2 bases.

Defects found and fixed: quality trimming (`-q`, `--nextseq-trim`) refused characters below the quality base (`qualtrim.pyx` accepts negative qualities); `--max-ee` summed with `Math.Pow` left to right instead of the 5.2 table and summation order; `--too-short-output` / `--too-long-output` without `-m` / `-M` were silently ignored (cutadapt refuses); with `--action lowercase` the info file of `--revcomp` pairs did not see the upper-casing when only read 2 had adapters.

## R32b addendum: one cutadapt kernel (F2840-F2842)

Sources: installed apt cutadapt 4.4 (`_kmer_finder.pyx`, `kmer_heuristic.py`, `adapters.py`, run); v5.2 `_kmer_finder.pyx`, `kmer_heuristic.py`, `adapters.py` read as text from raw.githubusercontent.com (not built). `kmer_heuristic.py` is the same in both (one comment differs); `_kmer_finder.pyx` changed from shift-or to shift-and.

Empty k-mers (error rates >= 1). Real 4.4 `KmerFinder([(0, None, [""])]).kmers_present("GGG")` is True; 5.2 shift-and sets the found bit of an empty word to the previous word's last bit (bit 63 when it comes first), so it never adds a match. Real 4.4 `-a AC -e 2 -O 8` writes an empty read for `GTN`, `T`, and `-e 1 -O 5` for `A` (the earlier report "cutadapt keeps GTN" holds for 5.2 only).

Cross-checks (`tools/review/oracles/B10/`):
- Old private kernel vs canonical kernel through `TrimAdapters` + `RunCutadaptPipeline`, 12,000 random option sets: in 4.4 mode identical for all cases except `;rightmost` (F2842); in 5.x mode differences only at error rates >= 1 (and `;rightmost`).
- 4.4 mode vs real cutadapt 4.4, 9,703 comparable cases: 42 reads-sets differed before (all `;rightmost`), 0 after.
- 3' `;rightmost` (not in 4.4) vs real 4.4 `-g reverse(ADAPTER)` on reversed reads, 24,000 reads: 0 differences.
- `cutadapt_kmer_filter_oracle.py` 1..4 25000: 5.2 mode vs transcription 0 of 100,000 differ; 4.4 mode vs the real finder 0 differ at rates >= 1, 219 differ at 0.34 / 0.9, all with a window ending past the read (out-of-bounds read in the 4.4 C code).
- `cutadapt44_kernel_real_oracle.py 3201 1500` -> `cutadapt44_kernel_real.jsonl.gz` (all adapter classes, `-e` 0..2000; refusals are rows with `out: null`: both 4.4 and 5.2 `PrefixComparer` reject a rate above 1 on an anchored `--no-indels` adapter, which the port accepted, F2843).
- `PhredToErrorProbability(q)` equals the `expected_errors.h` table bit for bit for q = 0..93.

Timing: `errorRate: 1e9`, one 13-nt read, was about 10 s (B20 A2-4); with the bounded chunk count the test limit of 5 s covers adapter compilation and matching.

## R33b: `--length-tag` group references

`modifiers.py` `LengthTagModifier` is `re.sub(r"\b" + tag + r"[0-9]*\b", tag + str(len), name)` when the tag occurs literally in the name; the template is parsed by CPython `re/_parser.py` `parse_template` (read from the installed Python). Oracle `tools/review/oracles/B10/cutadapt_length_tag_real_oracle.py` (apt cutadapt 4.4 run with `/usr/bin/python3.12`), corpus `cutadapt_length_tag_real_oracle.jsonl.gz`. Example: tag `(a)\101`, name `r (a)\101 aA`, length 7 gives `r (a)\101 (a)A7`. Pattern dialect: covered by F4053 below.

## Round 16 (p4): F4053 `--length-tag` pattern dialect, F4054 paired `--revcomp` with `--action lowercase`

- **F4053 (defect).** Only group syntax was translated; e.g. `x{,2}`, `a++`, `[a-z-[b]]`, `\Z`, `\p{L}`, `(?<n>a)`, `(?i)` and the iteration after an empty match behaved as .NET, not as Python. `PythonRegexTranslator` follows `Lib/re/_parser.py` 3.12 (read from the installed Python). Oracle `python_regex_length_tag_oracle.py` (CPython `re` called as `LengthTagModifier` calls it): seeds 1-3, 139,450 + 138,825 + 139,205 rows, 0 differences (49 before `re.sub`'s empty-match rule was ported); a 300-row sample through real `cutadapt` 4.4: 300 equal. Frozen: 3436 rows. Not supported: `\N{name}` (no Unicode name table in .NET; refused with `ArgumentException`).
- **F2556 / F4054 (defect).** No apt cutadapt has paired `--revcomp`; oracle `cutadapt_paired_revcomp_info_oracle.py` runs 5.2's `PairedReverseComplementer` call order over the installed 4.4 `AdapterCutter` / `InfoFileWriter`. 3000 rows: 485 `lowercase` rows with adapters on one side only differed, because `match_and_trim` upper-cases every read object it searches and the port left the mate without adapters as read. Fixed; seeds 1 and 2, 6000 rows, 0 differences; 400 frozen. The oracle drops cases whose orientation choice depends on the 4.4 / 5.2 aligner difference (5.x scores deletions before the first read base, `_align.pyx` first column; the port follows 5.2).

## B10 p12: `\N{name}` in `--length-tag` patterns (F4371)

- **Sources:** CPython 3.12 `Lib/re/_parser.py` (`_escape`, `_class_escape`), `unicodedata.lookup` behaviour of the installed CPython 3.12.3 (UCD 15.0.0); data `UnicodeData.txt`, `NameAliases.txt`, `DerivedAge.txt` of the apt package `unicode-data` 15.1.0 (Unicode licence), restricted to age <= 15.0 (`tools/review/oracles/B10/generate_unicode_names.py`: 35,296 names, 221 KB gzip).
- **Oracle:** `tools/review/oracles/B10/python_unicode_names_oracle.py`: the 35,296 listed and 108,218 algorithmic names are compared exhaustively by SHA-256 digest; lookup probes and `re.compile` rows.
- **Behaviour found:** table names and aliases are case-insensitive; the `HANGUL SYLLABLE ` and `CJK UNIFIED IDEOGRAPH-` prefixes and hexadecimal digits are upper case only; 4 or 5 hexadecimal digits; named sequences are refused by `re`; `re.sub` templates refuse `\N` (cutadapt then fails when a name holds the tag).
