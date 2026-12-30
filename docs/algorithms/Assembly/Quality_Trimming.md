# Quality Trimming (BWA / cutadapt running-sum)

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-TRIM-001 |
| Related Projects | Seqeron.Genomics.Alignment |
| Implementation Status | Production |
| Last Reviewed | 2026-11-25 |

## 1. Overview

Quality trimming removes low-quality bases from the ends of sequencing reads before assembly or alignment. This implementation uses the running-sum method introduced by BWA and reused by cutadapt: it subtracts a quality cutoff from each base's Phred score, computes partial sums toward each read end, and cuts at the index where the partial sum is minimal [1][2]. The method is specification-driven and exact (deterministic), and is refined relative to a naive per-base cutoff in that it tolerates isolated high-quality bases inside a low-quality tail [1]. Reads shorter than a minimum length after trimming are dropped.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Each base in a FASTQ read carries a Phred quality score `Q = -10·log10(P)`, where `P` is the estimated probability that the base call is wrong [3]. In the Sanger/Illumina-1.8+ encoding, qualities are stored as ASCII characters with an offset of 33: ASCII 33–126 encode Phred 0–93 [3]. Sequencing error rates rise toward read ends, so end trimming improves downstream accuracy.

### 2.2 Core Model

For a read with Phred qualities `q_0 … q_{l-1}` and cutoff `C`, define the per-base score `s_i = q_i − C`. To trim the 3' end, compute, for each index `x`, the partial sum from `x` to the end `Σ_{i≥x} s_i`, and cut the read at the index where this sum is minimal; the bases before that index are retained [1]. Equivalently (BWA), accumulate `C − q_i` from the 3' end and keep the position of the maximum accumulated value [2]. The same procedure applied to the other end trims the 5' end [1].

BWA's reference loop [2]:

```c
for (l = p->len - 1; l >= BWA_MIN_RDLEN; --l) {
    s += trim_qual - (p->qual[l] - 33);
    if (s < 0) break;
    if (s > max) max = s, max_l = l;
}
```

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | The trimmed sequence is a contiguous substring of the input read | A single cut index is chosen per end [1][2] |
| INV-02 | Trimmed length ≤ original length | Trimming only removes bases [1][2] |
| INV-03 | Cutoff < 1 ⇒ read is not trimmed (only the min-length filter may drop it) | BWA `trim_qual < 1` guard [2] |
| INV-04 | Every output read has length ≥ minLength | Post-trim min-length filter (§4.2) |
| INV-05 | Quality decoded as Phred = ASCII − offset (33 default, 64 opt-in), malformed qualities rejected | Sanger encoding [3]; BWA `qual - 33` [2]; cutadapt `--quality-base` [1] |

### 2.5 Comparison with Related Methods

| Aspect | Running-sum (this) | Naive per-base cutoff |
|--------|--------------------|------------------------|
| Boundary rule | argmin of partial sums up to the `s < 0` early break | first base ≥ cutoff from each end |
| Isolated good base in bad tail | may be retained [1] | always cut at first good base |
| Origin | BWA / cutadapt [1][2] | ad-hoc |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `reads` | `IReadOnlyList<(string sequence, string quality)>` | required | Reads with Phred+offset quality strings | non-null; `quality.Length == sequence.Length`; characters in [offset, `~`] |
| `minQuality` | `int` | 0 = off (cutadapt `-q` default none, `cli.py` `default=None`; the former 20 was unsourced) | Quality cutoff `C` for the 3' end only (3-argument overload = cutadapt `-q C` = `-q 0,C`; BWA `aln -q C`) | `< 1` disables trimming [2] |
| `cutoffFront` / `cutoffBack` | `int` | — | Separate 5'/3' cutoffs (5-argument overload; cutadapt `-q 5',3'`) | `< 1` leaves that end untrimmed |
| `minLength` | `int` | 0 (cutadapt `-m` default none; `cli.py` `default=None`; the former 50 was unsourced, R3-WP2 A20-9) | Reads shorter than this after trimming are dropped (cutadapt `-m`) | any |
| `phredOffset` | `int` | 33 | Quality ASCII offset (cutadapt `--quality-base`): 33 Sanger, 64 Illumina 1.3–1.7 | [33, 126] |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| return | `IReadOnlyList<string>` | Surviving trimmed sequences, in input order |

### 3.3 Preconditions and Validation

`reads`, and each read's sequence and quality, must be non-null (`ArgumentNullException`). Qualities are decoded by the canonical Core FASTQ decoder `QualitySequence(sequence, quality, phredOffset)` (Phred = `ASCII − offset`): a length mismatch or a character outside [offset, `~`] throws `ArgumentException` (Cock et al. 2010; Biopython `QualityIO`); before 2026-11 a short quality string threw `IndexOutOfRangeException`, a long one was silently ignored and characters below `!` decoded to negative Phred. The 5' and 3' passes run independently over the full read. A read whose trimmed length is `< minLength` (including fully removed reads, length 0) is excluded from the output.

## 4. Algorithm

### 4.1 High-Level Steps

1. Decode the qualities with `QualitySequence` (validation above). A cutoff `< 1` needs no special case: the first step of that end's scan is already negative, so the end is not trimmed (cutadapt loop; BWA's explicit `trim_qual < 1` guard) [1][2].
2. 3' end: over the full read `quality[0..n)`, scan from the end accumulating `(Phred − cutoff)`; stop as soon as the running sum becomes positive (the cutadapt/BWA `s < 0` early break, sign-flipped); set `end` to the index of the minimal partial sum reached before the break [1][2].
3. 5' end: independently over the full read `quality[0..n)`, scan from the start accumulating `(Phred − cutoff)` with the same early break; set `start` to one past the index of the minimal partial sum [1][2].
4. If `start ≥ end`, the good-quality segment is empty (cutadapt `start >= stop ⇒ (0,0)`): drop the read.
5. Otherwise, if `end − start ≥ minLength`, emit `sequence[start..end)`; else drop the read.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Phred decoding offset = 33 by default (`PhredAsciiOffset`), configurable (`phredOffset`, cutadapt `--quality-base`) [3].
- Min-length filter drops survivors below `minLength` (cutadapt `--minimum-length` semantics).
- This implementation reproduces cutadapt's `quality_trim_index` exactly, including the `s < 0` early break (the accumulator stops once the high-quality suffix/prefix outweighs the low-quality run) and the `start >= stop ⇒ empty` rule [1][2]. The early break is essential: it is what "allows some good-quality bases among the bad ones" — a high-quality base near an end protects the bases on its interior side from being trimmed by that end's pass. A naive global-minimum scan *without* the break over-trims (it would cut at the deepest minimum anywhere in the read).
- BWA additionally floors the 3' scan at `BWA_MIN_RDLEN = 35` [2]; this is available as the opt-in `bwaMinLength` (default 0 = cutadapt).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Trim all reads | O(n · r) | O(1) extra per read | n = reads, r = read length; two linear passes per read |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [SequenceAssembler.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs)

- `SequenceAssembler.QualityTrimReads(reads, minQuality, minLength)`: 3' end only with one cutoff (cutadapt `-q C`), Phred+33 (= `QualityTrimReads(reads, 0, minQuality, minLength)`).
- `SequenceAssembler.QualityTrimReads(reads, cutoffFront, cutoffBack, minLength, phredOffset = 33, bwaMinLength = 0)`: cutadapt `-q 5',3' --quality-base N -m minLength`; `bwaMinLength: SequenceAssembler.BwaMinReadLength` = BWA `aln -q`.
- `SequenceAssembler.TrimReads(reads, ReadTrimOptions)` → `TrimmedRead(Sequence, Quality)` records: the trimmed qualities are returned and cut identically to the bases (A8-5); `QualityTrimReads(reads, ReadTrimOptions)` returns the sequences only. Options: `CutoffFront`, `CutoffBack`, `MinLength`, `PhredOffset`, `BwaMinLength`, `NextSeqCutoff`, `TrimPolyATail`, `TrimPolyTHead`.
- `SequenceAssembler.NextSeqTrimIndex(sequence, phredScores, cutoff)`, `SequenceAssembler.PolyATrimIndex(sequence, revcomp = false)`: cutadapt 5.2 `nextseq_trim_index` / `poly_a_trim_index` ports.
- `SequenceAssembler.QualityTrimIndex(phredScores, cutoffFront, cutoffBack)`: line-by-line port of cutadapt 5.2 `qualtrim.quality_trim_index`, returns `[start, stop)`.

### 5.2 Current Behavior

Trimming runs the 5' pass and the 3' pass independently over the full read (cutadapt `quality_trim_index`), each with the `s < 0` early break; if the resulting windows cross (`start >= stop`) the read is dropped. A cutoff `< 1` leaves that end unchanged. Cross-checked against the installed cutadapt 5.2 on 5000 random reads (seed 2026; Phred+33/+64, cutoffs −3..45 per end, minLength 0..10): 5000/5000 identical. Reads with length `< minLength` after trimming (or `0`) are omitted. This is a single short scan per read, not a substring-search problem, so the repository suffix tree is not applicable.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Running-sum cut at the index of the minimal partial sum of `(q − cutoff)`, applied independently to both ends, **including the `s < 0` early break** [1][2].
- The `start >= stop ⇒ empty good-quality segment` rule [1].
- Phred+33 decoding (`ASCII − 33`) [2][3].
- Cutoff `< 1` disables trimming [2].

**BWA 35-base floor (opt-in, A8-2).** BWA's `bwa_trim_read` scans `for (l = p->len - 1; l >= BWA_MIN_RDLEN; --l)` with
`#define BWA_MIN_RDLEN 35` (`bwtaln.h`) [2], so the first 35 bases are never examined and a read keeps at least
min(35, length) bases. `QualityTrimReads(reads, cutoffFront, cutoffBack, minLength, phredOffset, bwaMinLength)` takes the
floor as `bwaMinLength` (`SequenceAssembler.BwaMinReadLength` = 35; default 0 = cutadapt's unrestricted scan, which is why
the default trims below 35 bases); `QualityTrimIndex(..., bwaMinLength)` applies it to the 3' scan (BWA has no 5' pass). The
MCP tool `quality_trim_reads` exposes it as `bwaMinLength`. Oracle: a verbatim transcription of `bwa_trim_read`
(`tools/review/oracles/B10/wp4_oracle.py`); 1500 random reads x 7 seeds (length 0..100, cutoff 0..30) give identical kept lengths.

**Intentionally simplified:** none for the trimming rule itself (cutadapt `quality_trim_index` and BWA `bwa_trim_read` are both reproduced).

**cutadapt `--nextseq-trim` and `--poly-a` (opt-in, A8-3).** `SequenceAssembler.NextSeqTrimIndex(sequence, phred, cutoff)` ports `qualtrim.nextseq_trim_index`: the 3' running sum with every `G` counted as quality `cutoff − 1` (NextSeq two-colour chemistry: a dark cycle reads as high-quality G). `SequenceAssembler.PolyATrimIndex(sequence, revcomp)` ports `poly_a_trim_index`: +1 per `A` (`T` for the head), −2 otherwise, maximal score with error rate ≤ 0.2 (`errors × 5 ≤ length`), tails/heads shorter than 3 ignored; comparisons are upper-case only as in cutadapt. `ReadTrimOptions` (`NextSeqCutoff`, `TrimPolyATail`, `TrimPolyTHead`) enables them in `TrimReads` / `QualityTrimReads(reads, options)` in cutadapt's `cli.py` order (nextseq → quality → poly-A → `-m`). Oracle: the installed cutadapt 5.2 functions themselves (`tools/review/oracles/B10/trim_nextseq_polya_oracle.py`): 20 000 random reads × (nextseq + poly-A + poly-T) = 60 000 index comparisons, 0 mismatches; 600 full-pipeline rows are the unit-test corpus.

**cutadapt adapter trimming (R3-WP5, F420).** `SequenceAssembler.TrimAdapters(reads, adapters, errorRate = 0.1, minOverlap = 3, times = 1, indels = true, adapterWildcards = true, readWildcards = false, action = Trim)` ports cutadapt's adapter model (`_align.pyx` `Aligner.locate`, `adapters.py`, `modifiers.py` `AdapterCutter`, `parser.py`, `cli.py`; file `SequenceAssembler.AdapterTrimming.cs`):

| `AdapterType` | cutadapt | Alignment flags (adapter = reference, read = query) | Removed |
|---|---|---|---|
| `Back` | `-a ADAPTER` | read start, read stop and adapter end may be skipped (`BACK`) | adapter + everything after |
| `Front` | `-g ADAPTER` | read start, read stop and adapter start free (`FRONT`) | adapter + everything before |
| `Anywhere` | `-b ADAPTER` | all four ends free (semi-global) | before if the match starts at read base 0, else after |
| `NonInternalBack` | `-a ADAPTERX` | read start + adapter end free (`BACK_NOT_INTERNAL`) | adapter + after, only at the 3' end |
| `NonInternalFront` | `-g XADAPTER` | adapter start + read stop free (`FRONT_NOT_INTERNAL`) | adapter + before, only at the 5' end |
| `AnchoredBack` | `-a ADAPTER$` | read start free (`SUFFIX`); full adapter required | adapter + after |
| `AnchoredFront` | `-g ^ADAPTER` | read stop free (`PREFIX`); full adapter required | adapter + before |

The alignment is cutadapt's: unit costs (mismatch / insertion / deletion = 1 error; scores +1 / -1 / -2), Ukkonen cut-off `k = floor(e * |adapter|)`, accepted when `length >= minOverlap` and `errors <= effective_length * e`
(an adapter `N` is a wildcard that is not counted in the length), best match = highest score, then fewest errors, then leftmost start (the `origin` rule of `locate`, including the stale-`origin` comparison of the final column
scan, which is reproduced on purpose). `-e >= 1` is a number of errors converted per adapter (`errors / non-N length`); `;rightmost` (`AdapterSpec.Rightmost`) aligns the reversed adapter and read. Several adapters: the best score wins, a tie goes to
the fewer errors, then to the first adapter; `times` repeats the round on the remaining read (`--times`). Anchored adapters with `indels = false` use cutadapt's `PrefixComparer` / `SuffixComparer` (Hamming, no DP).
Reads are compared upper-case (the output keeps the input case); `adapterWildcards = false` is cutadapt `-N` (plain upper-cased ASCII comparison, which is how the documentation examples with the non-DNA adapter `ADAPTER` run);
`readWildcards` is `--match-read-wildcards`. `AdapterSpec.Parse` accepts cutadapt's placement notation (`ADAPTERX`, `ADAPTER$`, `XADAPTER`, `^ADAPTER`, `N{5}`). `FindAdapterMatch` returns the best match of one read without trimming.
MCP tool `trim_adapters`. Oracle: `tools/review/oracles/B10/adapter_trim_oracle.py` (independent transcription of `_align.pyx` + `adapters.py`; 600 generated cases in `TestData/Assembly/adapter_trim_oracle.jsonl.gz`, 218 with at least one match, 11+ multi-round) and the 30 worked examples of cutadapt `doc/guide.rst`
(`Guide_*` tests; expected values are the strings printed in the documentation).

**Linked adapters, `--revcomp`, `--action`, adapter notation and FASTA lists (R3-WP9, F441–F443).** `LinkedAdapterSpec(Front, Back, FrontRequired, BackRequired)` (`LinkedAdapter` in `adapters.py`): the 5' adapter is searched first; a required adapter that is missing rejects the whole match (the read stays untouched, the 3' adapter is not even searched); the 3' adapter is searched in the read after the 5' adapter was removed; the match fails when both are missing; score and errors of the linked match are the sums. With `-a` only anchored / non-internal parts are required, with `-g` both are, `;required` / `;optional` override (`parser.py _make_linked_adapter`). The reported `AdapterMatch` has `Type = Linked`, `Parts` (5' and/or 3' match; 3' coordinates relative to the read after 5' removal) and, as `ReadStart`/`ReadStop`, cutadapt's `retained_adapter_interval`. `AdapterAction` = `modifiers.py AdapterCutter.action`: `Trim` (default), `Retain` (adapter kept; for linked adapters both), `Mask` (the part `Trim` would remove becomes `N`, offsets of `--times` rounds add up as in `adapters.remainder`), `Lowercase` (whole read upper-cased first — also when nothing matches — then removed part lower-case), `Crop` (aligned read part only; not with a linked match, where cutadapt itself fails: `LinkedMatch` has no `rstart`), `None` (reads untouched but, as in cutadapt, all `times` rounds are searched on the trimmed copy and reported — R3-WP5 stopped after one round). `retain`/`crop` with `times` > 1 are rejected as in cutadapt. `TrimAdapters(..., reverseComplement: true)` = `ReverseComplementer`: the full search runs on the read and on its reverse complement (dnaio `reverse_complement`: IUPAC-aware, `U`→`A`, case kept), the higher total match score wins, ties keep the original; `AdapterTrimmedRead.ReverseComplemented` is the `rc` flag. `SequenceAssembler.ParseAdapters(spec, AdapterOption, readFile)` parses cutadapt's adapter notation (`parser.py`): `name=`, `;e=`/`max_errors=`/`error_rate=`/`max_error_rate=`, `o=`/`min_overlap=`, `indels`/`noindels`, `anywhere` (regular 5'/3' adapters may also match partially at the other end: `Where.ANYWHERE`), `rightmost`, `required`/`optional`, `X{n}` repeats (`ExpandBraces`), `ADAPTER1...ADAPTER2`, `...ADAPTER` (`-a`), `ADAPTER...`, and `file:` / `^file:` / `file$:` FASTA lists (names = first header word; precedence record > file parameters > global). **FASTA reading (`ReadAdaptersFasta`, F911):** the reader is dnaio's `FastaReader` as cutadapt 5.2 uses it: a line break is `\n`, `\r\n` or a lone `\r`; every line is stripped (indented headers and sequence lines are valid); **blank lines and lines starting with `#` are skipped anywhere, including before the first header** (so a leading `# comment` is not an error); the `>` test runs on the stripped line; the header name is its first whitespace-separated word (an empty header gives no name); a first non-skipped line that is not a header is the only error (`FastaFormatError` in dnaio, `ArgumentException` here). Only whole lines whose first stripped character is `#` are comments. Verified on 300 generated texts against the real reader (288 parsed, 12 `FastaFormatError`), `adapters_fasta_oracle.py`. Oracle `adapter_trim_oracle.py` (independent transcription of `parser.py`, `adapters.py`, `modifiers.py`, dnaio `_conversions.h`): the guide's linked example is locked (its literal adapter `FIRST` contains an `I`, which cutadapt converts to `N`, so `FARST` is used), 520 generated cases (notation + linked + all actions + revcomp end to end; 105 with a linked match, 51 reverse-complemented) are the unit-test corpus.

**k-mer pre-filter (R17-WP6, default on, `kmerHeuristic: false` = plain aligner):** every cutadapt `SingleAdapter` first asks `kmer_finder.kmers_present(read)` (`kmer_heuristic.py` `create_positions_and_kmers`, same in 4.4 and 5.2, + `_kmer_finder.pyx`, which differs for empty k-mers, see below; anchored adapters with `--no-indels` use the `PrefixComparer`/`SuffixComparer` and no filter; a k-mer longer than 64 bases disables it). The filter is *not* exact, so the real tool does not report some alignable reads (a read that lies completely inside a `-b` adapter; an insertion at the 5' end of a `-g XADAPTER` match that shifts the second chunk out of its window): real cutadapt 4.4 rejected 4 of 4800 generated reads that the bare aligner accepts, 0 differences with the filter (`SequenceAssembler_Cutadapt44Real_Tests`).

**One kernel, two k-mer finders (R32b, F2840-F2842).** The k-mer finder of a rightmost adapter has the opposite roles (`RightmostFrontAdapter` = back adapter on the reversed strings, `RightmostBackAdapter` = front adapter); the port had them inverted, so partial rightmost matches were filtered out (F2842). The match tables, `Aligner.locate` and the k-mer pre-filter are only in `Seqeron.Genomics.Infrastructure` (`CutadaptAlignment.cs`), shared with `FastqParser.TrimAdapter`. With error rates of 1 or more `kmer_chunks` yields empty strings, and the versions differ: the 4.4 finder (shift-or) finds an empty k-mer in every non-empty window, so `-a AC -e 2 -O 8` empties `GTN`; the 5.x finder (shift-and, default here) never finds anything through one and keeps it. `cutadapt44Scoring` selects 4.4. A huge error count (`-e 1e9`; cutadapt itself runs out of memory) is bounded in the chunk count only: the k-mer set is the same, and the aligner keeps the requested rate, which widens the query window of anchored and non-internal adapters. A report that would list more than 1,000,000 error lengths is refused. As both versions (`PrefixComparer`), an anchored `--no-indels` adapter with a rate above 1 is refused (F2843). One 4.4 behaviour is not reproduced: its finder does not clamp a positive window end to the read length and reads past the string, so for reads shorter than a 5' window its answer depends on memory contents (219 of 100,000 random filters, all at rates below 1; no such read differed in 9,703 whole-tool cases). `--poly-a`: 4.4 also removes a 1-2 base tail, 4.5+ (the port) only tails of at least 3 bases (cutadapt CHANGES v4.5).

**cutadapt pipeline, paired-end and filters (R19d, F1365, F1700-F1729; file `SequenceAssembler.CutadaptPipeline.cs`).** `RunCutadaptPipeline(reads1, reads2?, CutadaptPipelineOptions)` runs the modifiers of `cli.py PipelineMaker.make` in cutadapt's order for single-end or paired input: unconditional cutting `-u/-U` (`UnconditionalCutter`, positive = from the start, negative = from the end), `--nextseq-trim`, `-q/-Q` (`-Q` defaults to a copy of the read 1 trimmer), the adapter cutters of read 1 (`-a/-g/-b`) and read 2 (`-A/-G/-B`; `AdapterCutter` per read) or `--pair-adapters` (`PairedAdapterCutter`: adapter i of read 1 and adapter i of read 2 must both match, the best pair by summed score then fewest summed errors, one round only, `--times` and `--revcomp` rejected), `-l`, `--trim-n`; then the filters in the order of `pipeline.py _set_output`: `-m` (`TooShort`), `-M` (`TooLong`), `--max-n` (`TooManyN`: a value below 1 is a fraction of the read length), `--max-ee`, `--discard-trimmed`, `--discard-untrimmed` (`DiscardTrimmed` / `DiscardUntrimmed` = "has / has no adapter match"). `-m/-M LEN1:LEN2` give one length per read (an empty part switches that read off). `--pair-filter any|both|first` (`steps.py PairedEndFilter`) decides whether one, both or the first read meeting a criterion discards the pair; when adapters were given for only one read, `--discard-untrimmed` uses `both` (cli.py `override_untrimmed_pair_filter`). `--interleaved` is `DeinterleaveReads` / `InterleaveReads` (names must pair up as dnaio `record_names_match`). The result carries the surviving reads and the counts of cutadapt's JSON `read_counts`. Verified against real cutadapt 4.4 on 201 runs (-A, -G, -B, `--pair-filter`, `--pair-adapters`, `--interleaved`, -M, `--max-n`, `--discard-*` and the combined pipeline; >= 500 pairs per feature; outputs and counts identical, `SequenceAssembler_CutadaptPairedReal_R19d_Tests`). MCP `trim_read_pairs`. `--poly-a` is not part of it (4.4 and 5.2 differ; `TrimReads` has it), `--rename` and reports are not ported; `;rightmost` is a 5.x feature that cutadapt 4.4 ignores for read 2 adapters (one pair of 5000 differed; the case is not in the oracle).

**seqtk `trimfq` (R19d, F1700-F1709; file `SequenceAssembler.SeqtkTrimfq.cs`).** `TrimFastqPhred(reads, SeqtkTrimOptions)` / `PhredTrimIndex` reproduce `seqtk trimfq` 1.4. seqtk's source text was not opened (only the apt binary is allowed); the rules were derived from the binary and are locked by 4500 reads: error probability `p = 10^(-Q/10)` with `Q = max(char - 33, 3)`; the kept part is the maximum-scoring segment of `s += q - p` (`-q`, default 0.05; Mott's modified algorithm: `s` restarts at 0 when it becomes negative); a segment shorter than `-l` (default 30) is replaced by the window of exactly `-l` bases with the largest sum of raw quality characters (first on ties) or, when the segment is empty, by the first `-l` bases; a read not longer than `-l` stays whole; `-b/-e/-L` (any non-zero value) cut fixed lengths from the left / right and keep at most `-L` bases from the 5' end (the quality rule is off; FASTA input has only this mode). Empty reads are written. MCP `quality_trim_reads` with `method = "seqtk_trimfq"`; test `SequenceAssembler_SeqtkTrimfqReal_R19d_Tests` (45 option sets x 100 reads vs the real binary).

**Demultiplexing, side outputs and report files (R25b, F2340-F2343; file `SequenceAssembler.CutadaptDemux.cs`).** `CutadaptPipelineOptions.Output` / `PairedOutput` (`-o/-p`) with `{name}` send every read (pair) to the file of the adapter of the last match on read 1 (`Demultiplexer` / `PairedDemultiplexer`); untrimmed reads go to the `unknown` file, or to `UntrimmedOutput`, or are dropped with `DiscardUntrimmed`. `{name1}` and `{name2}` in both templates give combinatorial files (`CombinatorialDemultiplexer`, `unknown` for a read without match; with `--discard-untrimmed` only the full combinations exist). Adapter names are the specification names, else consecutive numbers over the unnamed adapters of read 1 then read 2 (`CutadaptAdapterNames`). Outside demultiplexing `--untrimmed-output`, `--too-short-output`, `--too-long-output` and their paired variants receive the reads the corresponding filter removes. `WriteInfo` / `WriteRest` / `WriteWildcards` return the texts of `--info-file` (quirks reproduced: the columns are cut from the *original* read with the coordinates found on the already quality-trimmed one; linked adapters give the `;1` / `;2` rows), `--rest-file` and `--wildcard-file` (both fail on a linked match, as the tool). Nothing is written to disk: `CutadaptPipelineResult.Files` maps each path to its records. The combinations cutadapt refuses (`{name}` in only one template, `--discard-trimmed` or `--pair-adapters`+`{name1}` when demultiplexing, one-sided paired outputs, the same path twice, ...) throw `ArgumentException`.

**Adapter index (F2340, F2450; default on).** cutadapt 5.2 indexes anchored adapters without wildcards and with at most three errors as soon as there are two 5' or two 3' ones (`AdapterCutter._regroup_into_indexed_adapters`, `AdapterIndex`), and this changes results: the score of a match is its number of matching bases; an affix that two adapters claim with the same number of matches is removed from the index, so such a read is not trimmed; the indexed adapters are searched after the others; an `N` in the affix is looked up as `A` and re-aligned. This is the default of `TrimAdapters`, `FindAdapterMatch`, `RunCutadaptPipeline` (`AdapterIndex = null`) and the MCP tools; `false` is `--no-index`. `cutadapt44Index` (opt-in) builds it as cutadapt 4.4 does (only above five adapters, at most two errors, an ambiguous affix goes to the first adapter). `Cutadapt44Scoring` (F2344, F2841): 4.4 does not penalise leading adapter deletions, 5.x does, and its k-mer finder matches empty k-mers. The index is refused above 10 million strings (cutadapt has no such bound, only memory).

**`--revcomp`, `--poly-a`, `-x/-y`, `--rename` and the report (R26b, F2451-F2453; from the cutadapt 5.2 sources).** Modifier order: cuts, quality trimming, adapters (with `--revcomp` both orientations: single-end the reverse complement, paired the swapped pair, higher total score wins, `" rc"` appended unless `--rename`), `--poly-a` (read 1 tails, read 2 poly-T heads, at least 3 bases; `Cutadapt44PolyA` = 4.4: no minimum, read 2 like read 1), `-l`, `--trim-n` (upper-case `N` only), `Prefix`/`Suffix` (`{name}` = last adapter or `no_adapter`), `Rename` (`{header} {id} {comment} {cut_prefix} {cut_suffix} {adapter_name} {match_sequence} {rc}`; pairs: `{rn}`, `{r1.x}`, `{r2.x}`; the renamed ids must still match). Paired input must have matching record names (dnaio `record_names_match`: the id up to the first space or tab, a trailing 1/2/3 of both ignored). `CutadaptPipelineResult.Statistics` carries cutadapt's report: `FullReport()` (without the header lines that name program version and command), `MinimalReport()`, `ToJson()` (`read_counts`, `basepair_counts`, `adapters_read1/2`, `poly_a_trimmed_read1/2`); `GcContent` = `--gc-content`/100. MCP `trim_read_pairs`: `report`, `rename`, `prefix`, `suffix`, `polyA`, `revcomp`.

**Remaining read-processing options (R27b, F2550-F2557; from the cutadapt 5.2 sources).** `Length2` = `-L` (read 2 only; `-l` alone shortens both). After `--trim-n`, in `cli.py` order: `LengthTag` = `--length-tag` (names containing the tag literally: `re.sub(r"\bTAG[0-9]*\b", TAG + trimmed length, name)`; TAG is a Python pattern, translated from CPython 3.12's parser to .NET (`PythonRegexTranslator`, F4053: the same patterns are refused, `{,n}`, possessive quantifiers, sets, `\s`, `\Z`, escapes, verbose mode, groups, conditionals, look-behind and `re.sub`'s iteration after an empty match behave as in Python; `\N{name}` resolves as CPython 3.12's `unicodedata.lookup` (Unicode 15.0.0: names, aliases, the algorithmic Hangul syllable and CJK unified ideograph names; `PythonUnicodeNames`, F4371; the name table is modified data of the Unicode Character Database, Copyright © 1991-2023 Unicode, Inc., Unicode licence, notice in `Data/unicode15_names.txt.gz`); in `--length-tag` the same tag is also the replacement template, where `re.sub` refuses `\N`, so such a run fails only when a read name holds the tag literally, as cutadapt) and, with the length appended, a Python replacement template, so group references work as in cutadapt, including a `\1` directly before the length becoming a two-digit reference), `StripSuffixes` = `--strip-suffix` (in order; an empty suffix empties the name, as `name[:-0]` does), `-x/-y`, `ZeroCap` = `-z` (quality characters below `QualityBase` become quality 0), then `--rename`. Filter order: `-m`, `-M`, `--max-n`, `--max-ee`, `MaxAverageErrorRate` = `--max-aer` (expected errors / length > rate, rate in (0, 1), empty reads kept, ignored without qualities), `DiscardCasava` = `--discard-casava` (`:Y:` at positions 1-3 of the header part after the first space), then discard-trimmed/untrimmed or demultiplexing; `--pair-filter` applies. As 5.2, the `--max-aer` count is absent from the text and JSON reports (`report.py FILTERS` has no key for it); it is `Counts.TooHighAverageErrorRate`. `WriteInfoPaired` = `--info-file-paired` (`PairedInfoText`; only together with `WriteInfo`, as `cli.py`). With paired `--revcomp` both reads are searched by the adapters of both, so under `--action lowercase` both come out upper-cased outside the matches even without adapters of their own, and the info files of a swapped pair list the matches against the reverse complement of the unswapped read, as 5.2 does (F4054). `--max-ee` / `--max-aer` sum the 5.2 `expected_errors.h` table in four accumulators, so reads exactly at a threshold decide as in the tool. Quality trimming accepts characters below the quality base (negative qualities, `--quality-base 64` Solexa files), as `qualtrim.pyx`. `--too-short-output` / `--too-long-output` without `-m` / `-M` are refused. Oracle `cutadapt_r27b_oracle.py`: 600 rows from real cutadapt 4.4 (`-L`, `--info-file-paired` and `--max-aer`, which 4.4 lacks, against equivalent 4.4 runs).

**Options without effect on the records (not modelled).** `-j/--cores` (and `--buffer-size`): parallel workers process chunks that `runners.py` writes back in input order and sum the statistics, so the output equals the single-core run. `--compression-level`/`-Z`, `--fasta`, `--quiet`, `--debug` concern file encoding and logging; the library returns records.

**Other tools.** The k-mer / trimming models of other tools (Trimmomatic SLIDINGWINDOW / LEADING / TRAILING live in `QualityScoreAnalyzer`, IO).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Both-end passes run independently over the full read | Resolved | Matches cutadapt `quality_trim_index` exactly | accepted | Cutadapt runs the 5' and 3' passes independently, then drops the read if `start >= stop` [1] |
| 2 | `minLength` post-trim filter | Assumption | Drops short survivors | accepted | cutadapt min-length semantics |
| 3 | Single cutoff (3-argument overload) trims the 3' end only | Resolved (audit A8-1) | Equals cutadapt `-q C` = `-q 0,C` ("If only one cutoff is given, it is used for the 3' end only") and BWA `aln -q C`; both ends need both cutoffs (`cutoffFront`, `cutoffBack`) | resolved | cutadapt 5.2 `quality_trim_index(q, 0, C)` oracle `tools/review/oracles/B10/trim_cutadapt_oracle.py`, 20000/20000 identical |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| All-high-quality read | unchanged | partial-sum minimum at the end [1] |
| All-low-quality read | dropped (length 0) | both end passes consume the read [1] |
| Cutoff ≤ 0 | unchanged (subject to min-length) | BWA `trim_qual < 1` [2] |
| Trimmed length < minLength | read dropped | min-length filter (INV-04) |
| Empty `reads` | empty result | nothing to process |
| `reads` null | `ArgumentNullException` | input validation |
| quality length ≠ sequence length, or character outside [offset, `~`] | `ArgumentException` | malformed FASTQ (Cock et al. 2010) via `QualitySequence` |

### 6.2 Limitations

The Core method does not guess the encoding (cutadapt has no detection and requires `--quality-base`); `phredOffset` is explicit. The MCP tool `quality_trim_reads` auto-detects it when `phredOffset` is omitted (A8-4) by calling the canonical IO `QualityScoreAnalyzer.DetectEncoding(IEnumerable<string>)` over all reads (Cock et al. 2010: a character below ASCII 64 proves Phred+33; none below 64 and one above `J` infers Phred+64); input confined to the ASCII 64–74 overlap is ambiguous and the canonical detector's `PARSE-FASTQ-001` gate throws in Strict mode (pass `phredOffset`; Permissive defaults to Phred+33). The wrapper reports the offset used (`phredOffset` in the result). Does not perform adapter removal or per-window (sliding-window) trimming.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var reads = new[] { ("ACGTACGTAC", "KI;<)(,%#$") }; // Phred 42,40,26,27,8,7,11,4,2,3
IReadOnlyList<string> kept = SequenceAssembler.QualityTrimReads(reads, minQuality: 10, minLength: 1);
// kept[0] == "ACGT"  (trimmed to the first four bases)
```

**Numerical walk-through (cutadapt example [1]):**

Qualities `42,40,26,27,8,7,11,4,2,3`, cutoff 10. After subtraction: `32,30,16,17,-2,-3,1,-6,-8,-7`. Partial sums from the end: `(70),(38),8,-8,-25,-23,-20,-21,-15,-7`. Minimum `-25` at index 4 → keep the first four bases [1].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [SequenceAssembler_QualityTrimReads_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Alignment/SequenceAssembler_QualityTrimReads_Tests.cs) — covers `INV-01`–`INV-05`
- Evidence: [ASSEMBLY-TRIM-001-Evidence.md](../../../docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md)

## 8. References

1. Cutadapt project. 2024. Source `src/cutadapt/qualtrim.pyx` v5.2 (https://raw.githubusercontent.com/marcelm/cutadapt/v5.2/src/cutadapt/qualtrim.pyx) and `cli.py` `parse_cutoffs` (single value → (0, C)).  Algorithm details — Cutadapt documentation (quality trimming). https://cutadapt.readthedocs.io/en/stable/algorithms.html
2. Li, H. BWA source: `bwa_trim_read` (bwaseqio.c) and `BWA_MIN_RDLEN` (bwtaln.h). https://github.com/lh3/bwa/blob/master/bwaseqio.c , https://github.com/lh3/bwa/blob/master/bwtaln.h
3. Cock, P.J.A., Fields, C.J., Goto, N., Heuer, M.L., Rice, P.M. 2010. The Sanger FASTQ file format for sequences with quality scores, and the Solexa/Illumina FASTQ variants. Nucleic Acids Research 38(6):1767–1771. https://doi.org/10.1093/nar/gkp1137
