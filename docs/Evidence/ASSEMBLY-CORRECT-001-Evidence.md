# Evidence Artifact: ASSEMBLY-CORRECT-001

**Test Unit ID:** ASSEMBLY-CORRECT-001
**Algorithm:** K-mer spectrum (two-sided) read error correction
**Date Collected:** 2026-06-13

---

## Online Sources

### Musket: a multistage k-mer spectrum-based error corrector for Illumina sequence data

**URL:** https://academic.oup.com/bioinformatics/article/29/3/308/257257/Musket-a-multistage-k-mer-spectrum-based-error
**Accessed:** 2026-06-13 (retrieved via WebFetch of the OUP article page)
**Authority rank:** 1 (peer-reviewed paper, *Bioinformatics*) / 3 (reference tool)

**Key Extracted Points:**

1. **Trusted vs untrusted k-mer:** Quoted from the article — "the *k*-mers whose multiplicity exceeds a coverage *cut-off* are deemed to be trusted and otherwise, untrusted." The cut-off is chosen automatically from "the smallest density around the valley" of the k-mer coverage histogram.
2. **Trusted base rule:** "If a base is covered by any trusted *k*-mer, the base is deemed to be trusted and untrusted, otherwise."
3. **Single-substitution assumption:** "our two-sided correction conservatively assumes that there is at most one substitution error in any *k*-mer of a read."
4. **Two-sided correction goal:** "our two-sided correction aims to find a unique alternative base that makes all *k*-mers that cover position *i* trusted"; it evaluates "both the leftmost and the rightmost *k*-mers that cover position *i*."
5. **Ambiguity rule:** "For a single base, if more than one alternative is found to make both the leftmost and the rightmost *k*-mers trusted, the base will keep unchanged as a result of ambiguity."

### Quake: quality-aware detection and correction of sequencing errors

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC3156955/
**Accessed:** 2026-06-13 (retrieved via WebFetch of the PMC full text)
**Authority rank:** 1 (peer-reviewed paper, *Genome Biology*)

**Key Extracted Points:**

1. **Trusted/untrusted definition:** "high coverage *k*-mers as *trusted*, because they are highly likely to occur in the genome, and low coverage *k*-mers as *untrusted*."
2. **Trusted base / region:** corrections keep "every base covered by the right-most trusted *k*-mer to be correct and removing them from the error region" — bases within trusted k-mers are not modified.
3. **Correction search:** corrections are searched until "a set of corrections *C* makes all *k*-mers in the region trusted"; errors are localized first to the intersection, then the union, of the read's untrusted k-mers.
4. **Edit model:** corrections are "single-base edits (edit distance)" / "nucleotide edits" — substitutions over the four nucleotides.

### Mining statistically-solid k-mers for accurate NGS error correction

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC6311904/
**Accessed:** 2026-06-13 (retrieved via WebFetch of the PMC full text)
**Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points:**

1. **Solid k-mer:** "A k-mer frequently occurring in NGS reads" that "often does not contain any sequencing error."
2. **Weak k-mer:** a k-mer not meeting the frequency threshold f0, which "often contains sequencing errors."
3. **Two-sided correction:** a correction is accepted only when forward and backward searches meet and "the k-mers contained in both of them are solid," ensuring unambiguous solutions.


### Musket 1.1 reference implementation (source code, read in full)

**URL:** https://sourceforge.net/projects/musket/files/latest/download (musket-1.1.tar.gz, 2013-10-09; musket.sourceforge.net)
**Accessed:** 2026-11-25 (B10 review). Compiling the downloaded tarball was not permitted in the review sandbox, so the
reference is a line-by-line Python transcription of the files below (scratch oracle `musket_oracle.py`, code summarised here).
**Authority rank:** 1 (authors' published implementation)

Files read: `paracorrect.cpp` (successor, predecessor, selectAllMutations, paraCorrectCoreTwoSides, paraCorrectCore,
ParaCorrect), `paracorrect.h` (CorrectRegionPingComp/PongComp), `voting.cpp` (voteErroneousRead, fixErroneousBase,
isTrimmable), `kmer.cpp` (2-bit encode table: non-ACGT → A; `operator<` = memcmp over packed bytes; twin),
`main.cpp`/`thread.cpp` (canonical counting `rep = km < twin ? km : twin`, one count per occurrence; singleton k-mers
removed; `-minmulti` fixed watershed), `option.h/.cpp` (defaults: k=21, `-maxiter 2`, `-maxerr 4`, `-maxtrim 0`).

**Key extracted points:**

1. Trusted test is `getKmerMulti(rep) >= watershed` (paper text: "exceeds"); a base is solid when covered by a trusted k-mer.
2. Stage 1 (`paraCorrectCoreTwoSides`): if all bases solid → error-free. Else for ipos = 0..L-1 skip solid bases;
   candidates = trusted alternatives of the rightmost covering k-mer (start min(ipos, L-k)) ∩ those of the leftmost
   (start max(0, ipos-k+1)); exactly one → return that single correction. `ParaCorrect` applies it and repeats
   (≤ maxIters).
3. Stage 2 (`paraCorrectCore`, for nerr = 1..numErrors, stride = numErrors − nerr + 1, regions popped from a std heap,
   longest-first then shortest-first): extend each trusted k-mer run right/left; untrusted k-mer → unique trusted
   alternative, else highest multiplicity (strict >, first wins) among alternatives whose next `stride` k-mers are
   trusted; >nerr corrections within k bases → drop them and stop.
4. Stage 3 (`voteErroneousRead` + `fixErroneousBase(minVote 3)`): every untrusted k-mer votes for each trusted single
   substitution; positions whose max vote is reached by exactly one base are changed.
5. Code defects (not followed, see Deviations): (a) stage-1 `lkm` for reads shorter than 2k−1 is advanced from the
   k-mer at 0 and becomes a spliced string; (b) stage-2 left extension calls `predecessor(seq, ipos - 1, ..)`, whose
   first prepended base is seq[ipos−2] (successor is called correctly with `seq + ipos + 1`).

## Reference numbers (B10 review, 2026-11-25)

Oracle = Python transcription of musket-1.1 with defects (a)/(b) corrected; C# via a scratch console harness.

| Run | Cases | Agreement |
|---|---|---|
| Random (seed 2026): k 1–8, cut-off 1–4, 1–25 reads ≤ 40 bp from both strands, 0–3 substitutions, 3 % N; half 3-arg default, half random options (canonical 70 %, maxiter 1/2/3/10, maxerr 0/1/2/4) | 3000 | **3000/3000** identical outputs |

Of the 3000: 1219 change at least one read; in 519 stages 2–3 change the result vs stage 1 alone; 366 differ from
musket-1.1 verbatim (340 via defect (a), only reachable with reads < 2k−1; 34 via defect (b)).

Hand cases (oracle and C#):

| Case | Reads (k, cut-off) | Former Seqeron | Musket rule (this unit) |
|---|---|---|---|
| leftmost/rightmost probe | TCTCT, TCGCT (3, 2) | TCGCT unchanged (middle CGC→CTC untrusted) | TCTCT |
| reverse-strand reads | 3×GAAGCCTGTAATC + GATTACGGGCTTC (3, 2) | AATTACGGGCTTC (false G→A, real error kept) | canonical: GATTACAGGCTTC; forward-only 3-arg: AATTACGGGCTTC (documented) |
| two errors in one k-mer | 3×AAAAAAAA + AACCAAAA (4, 2) | unchanged | maxerr 0/1: unchanged; maxerr ≥ 2 (Musket): AAAAAAAA |
| one correction per iteration | 3×ACGGTCATTGCAGTCCAT + ACGTTCATTGCAGTACAT (4, 2, forward, maxerr 0) | both fixed | maxiter 1: ACGGTCATTGCAGTACAT; maxiter 2: ACGGTCATTGCAGTCCAT |
| voting stage | ACAATCTTCA, ACAATTGTCA, ACTATTGTCA (3, 2, Musket) | — | all ACAATTGTCA (stage 3 fixes read 0) |
| defect (b) | CGCGT, ACCGT (3, 2, Musket) | — | ACCGT kept (musket-1.1 verbatim: CGCGT) |

---

## R1-WP8 addendum (2026-12-02): automatic cut-off (A9-3) and exact Musket 1.1 behaviour (A9-5)

**Source re-opened:** musket-1.1.tar.gz (sourceforge.net/projects/musket/files/musket-1.1.tar.gz, fresh empty directory, read as untrusted data): `main.cpp` (`findWatershed`, stages 1-5), `thread.cpp` (`allfillup`, `filtration`, `excludeunique`), `thread.h` (`DEFAULT_MAX_MULTI 512`), `option.cpp` / `option.h` (`threshold = -1`, `-k` default 21, `nthreads = 2`, `ratio = 4` → 1 worker, `MAX_SEQ_LENGTH 255`, `lowercase`), `kseq.cpp` (`toupper`), `kmer.cpp`, `paracorrect.cpp`, `voting.cpp`. Compiling the tarball (`make`) was refused by the sandbox classifier, so the reference remains a line-by-line transcription (`tools/review/oracles/B10/musket_cutoff_oracle.py`); hand-off for a human to build and diff: `docs/Validation/review-2026-09/R1-WP8-musket-binary-handoff.md` (superseded by `docs/Validation/review-2026-09/B10-binaries-handoff.md`, one container for all binaries).

**findWatershed (read in full):** `valleyIndex = 2`; `for i = 3..size-1: if f[i] > f[valleyIndex] break; valleyIndex++` (so `valleyIndex = i-1` at the break); `valleyIndex++` (→ the first rising bin, ≥ 3); `peakIndex` = first strict maximum of `f[valley..]`; `minMulti = f[valley]`; `for i = valley+1..peak-1: if f[i] < 100 continue; if f[i] < minMulti {minMulti = f[i]; valleyIndex = i}`; the result is `valleyIndex` (the shift-to-origin and mean/std blocks are `#if 0`). `-minmulti` default: `option.cpp` `int threshold = -1`, `value < 0 ? -1 : value`; non-`-multik` mode `opt.watershed = threshold`, so the default is the estimate (the usage text claiming `default=0` is wrong).
**Histogram:** `excludeunique` puts every k-mer of multiplicity ≥ 2 in `freqs[min(m, 511)]`, `maxMulti` starts at 1; stage 4 merges `j = 2 .. j < min(512, maxMulti)` (the top multiplicity bin is dropped), then `resize(maxMulti)` when `maxMulti < 512`. One worker with the defaults (`nmasters = nthreads / ratio = 0 → 1`, `nworkers = 2 - 1`), so the histogram is deterministic; with more workers the drop of the running top bin depends on thread layout (not reproduced). The scan can run past the vector (no rise, or length < 3: undefined behaviour in C++); the never-written bins read 0 in practice (the dropped top bin and the capacity left by a shrinking `resize`), modelled the same.
**Counting is exact:** stage 1 inserts a k-mer into the hash table on its second sight (Bloom false positives only add entries), stage 2 counts every occurrence of the tabulated k-mers, stage 3 erases multiplicity < 2; so the Bloom filter cannot change any multiplicity ≥ 2 and singletons are always absent.

**A9-5 claimed deviations, verified line by line:**

| Claim | Source line | Verdict |
|---|---|---|
| singleton k-mers dropped (cut-off effectively ≥ 2) | `thread.cpp excludeunique`: `if (multi < 2) kmap->erase`; `option.h getKmerMulti` returns 0 for absent | true → `VerbatimMusket11` |
| `-minmulti 0` accepted (cut-off not floored) | `option.cpp` `threshold = value < 0 ? -1 : value` | true → cut-off 0 allowed under `VerbatimMusket11` |
| output keeps input case of uncorrected bases | `kseq.cpp kseq_read`: `seq->seq.s[l++] = toupper(c)` on every read; only `-lowercase` lowercases corrections (`paracorrect.cpp` 570/587/601) | **false for the program** (true only inside `ParaCorrect`): the library's upper-cased output is Musket's |
| stage-1 left k-mer for reads < 2k−1 | `paracorrect.cpp` `paraCorrectCoreTwoSides`: `lkm.forwardBase(seq[ipos])` for `ipos >= k` and unconditionally in the tail loop | true → `VerbatimMusket11` |
| stage-2 `predecessor(seq, ipos - 1, …)` skips a base | `paracorrect.cpp` left extension | true → `VerbatimMusket11` |
| new: reads longer than 255 are neither counted nor corrected | `main.cpp` 269, 370, 654, 842: `seqLen > MAX_SEQ_LENGTH` (255, `option.h`) → `continue` | true → `VerbatimMusket11` |

**Reference numbers (oracle = transcription vs C#, harness `wp8h`, seed 2026):**

| Run | Cases | Agreement |
|---|---|---|
| random reads (k 2-12, genome 30-250 bp, coverage 1-60x, error 0-8 %, both strands, 2 % N, canonical 80 %, maxiter 1/2/3/10, maxerr 0/1/2/4, explicit cut-off 1-4 or auto, 50 % MusketExact incl. cut-off 0) | 2000 | histogram 2000/2000, cut-off 2000/2000, corrected reads 2000/2000; 953 change a read; 1167 automatic: **357 fall off the histogram (no rise; estimate = histogram length)**, 810 find a rise; auto cut-offs 3 (453), 4 (243), 5 (156), 6 (85), 7 (50), 8 (26) … 511 |
| large genomes (3-12 kb, k 9-15, 10-50x, 0.5-2 % error; bins > 100 present) | 12 | histogram, cut-off, corrected reads 12/12; cut-offs 3-7, none fell off |
| MusketExact vs default-mode on the 992 exact cases | 992 | 67 differ (31 by the two code defects alone, 36 by the singleton rule) |

Hand rows (oracle = C#): see TestSpec addendum (histograms, `findWatershed` table, 12-read auto row: estimate 5 vs cut-off 3, defect rows, singleton row, 300-base read row).

---

## Documented Corner Cases and Failure Modes

### From Musket (Liu et al. 2013)

1. **Ambiguous position:** more than one alternative base makes the covering k-mers trusted → the base is left unchanged (no correction made).
2. **At-most-one-error assumption:** the two-sided rule assumes ≤1 substitution per k-mer; multiple close errors within one k-mer may not be correctable.

### From Quake (Kelley et al. 2010)

1. **No correcting set:** when no single set of corrections makes the region's k-mers trusted, the read is left uncorrected (and in Quake, may be trimmed/discarded — out of scope here).
2. **Solid k-mer containing an error / weak k-mer without an error:** the frequency cut-off cannot perfectly separate erroneous from correct k-mers (general limitation of k-spectrum methods).

---

## Test Datasets

### Dataset: Derived single-substitution worked example (k=3, cut-off=2)

**Source:** Constructed from the Musket/Quake definitions above; all intermediate counts derived by hand and confirmable from the formal rules.

| Parameter | Value |
|-----------|-------|
| Reads | `ACGTACGT` ×3 (true), `ACGTTCGT` ×1 (substitution A→T at index 4) |
| k | 3 |
| Trusted cut-off (minKmerFrequency) | 2 |
| k-mer spectrum | ACG=7, CGT=8, GTA=3, TAC=3, GTT=1, TTC=1, TCG=1 |
| Trusted k-mers (≥2) | ACG, CGT, GTA, TAC |
| Untrusted k-mers (<2) | GTT, TTC, TCG |
| Erroneous read positions covered only by untrusted k-mers | index 4 only |
| Unique correcting base at index 4 | A (C→GTC absent; G→GTG absent; only A→GTA,TAC,ACG all trusted) |
| Expected output | `ACGTACGT` ×4 (error read fully corrected; true reads unchanged) |

### Dataset: Ambiguity example (k=1, cut-off=2)

**Source:** Constructed to exercise the Musket ambiguity rule (>1 valid alternative → unchanged).

| Parameter | Value |
|-----------|-------|
| Reads | `A`, `A`, `C`, `C`, `G` |
| k | 1 |
| Trusted cut-off | 2 |
| 1-mer spectrum | A=2, C=2, G=1 |
| Trusted 1-mers (≥2) | A, C |
| Correction of read `T` | candidates A and C both yield a trusted 1-mer → ambiguous → unchanged |
| Expected output for `T` | `T` (unchanged) |

---

## Assumptions

1. **ASSUMPTION: Default parameter values** — Musket/Quake choose k and the coverage cut-off automatically from the data (coverage-histogram valley); the library exposes both as parameters. **Round-1 audit A9-2 (WP3): defaults sourced and unified (library = MCP = `.mcp.json`)**: `kmerSize = 21` (musket-1.1 `option.cpp`, read: `opt.klist.push_back(make_pair(21, 536870912))` when `-k` is absent) and `minKmerFrequency = 3` (musket-1.1 `main.cpp`: with the default `-minmulti -1` the cut-off is the histogram valley, `valleyIndex = 2`, advanced by the plateau scan and then `valleyIndex++`, so the estimate is always >= 3; 3 is the smallest cut-off Musket itself can choose; the valley estimate is a separate item A9-3). Previously library 15/2 vs MCP 21/3. **A9-1: 3-arg overload now canonical** (`ErrorCorrectionOptions.TwoSided`); oracle `correct_default_oracle.py` (musket_oracle, two-sided stage to convergence): row ACAAAGCACCTCAAC… canonical → `ACCAAGCACCTCAAC,TACCAATCACTTCTA,TTGCGTTACCAAGCA,GTGCTTGGTAACGCA,GCGTTACCAAGCACC,TGCTTGTTACCGCAA,CACCTCTACGGGTAA,CGTTACCAAGCACCT` vs forward-only `…GTGCTTGGGAACGCA,ACGTTACCAAGCACC,…CACCTCTACGGGTAT…`; F32 reads canonical `GATTACAGGCTTC`, forward `AATTACGGGCTTC`. Tests pass k and cut-off explicitly except the default-parameter tests; the algorithm's correctness for given (k, cut-off) is fully source-defined.

---

## Recommendations for Test Coverage

1. **MUST Test:** single-substitution read is fully corrected to the trusted sequence (worked example k=3, cut-off=2) — Evidence: Musket two-sided rule (find unique base making covering k-mers trusted).
2. **MUST Test:** position covered by a trusted k-mer is never modified — Evidence: Musket/Quake "base covered by any trusted k-mer is trusted."
3. **MUST Test:** ambiguous position (>1 valid alternative) is left unchanged — Evidence: Musket ambiguity rule.
4. **MUST Test:** no valid correcting base → base unchanged — Evidence: Quake "no set of corrections makes the region trusted" → uncorrected.
5. **MUST Test:** output count and per-read length are preserved (substitution-only model) — Evidence: Quake/Musket nucleotide-edit (substitution) model.
6. **SHOULD Test:** correct reads pass through unchanged — Rationale: trusted reads must not be altered.
7. **SHOULD Test:** case-insensitive handling (lowercase input upper-cased) — Rationale: matches existing analyzer convention.
8. **COULD Test:** reads shorter than k contribute no k-mers and are returned unchanged — Rationale: boundary of the k-mer window.
9. **MUST Test:** null reads → ArgumentNullException; kmerSize < 1 → ArgumentOutOfRangeException — Rationale: documented failure modes.

---

## References

1. Liu Y, Schmidt B, Maskell DL (2013). Musket: a multistage k-mer spectrum-based error corrector for Illumina sequence data. *Bioinformatics* 29(3):308-315. https://doi.org/10.1093/bioinformatics/bts690
2. Kelley DR, Schatz MC, Salzberg SL (2010). Quake: quality-aware detection and correction of sequencing errors. *Genome Biology* 11:R116. https://doi.org/10.1186/gb-2010-11-11-r116
3. Song L, Florea L (2018, retrieved 2026-06-13). Mining statistically-solid k-mers for accurate NGS error correction. PMC6311904. https://pmc.ncbi.nlm.nih.gov/articles/PMC6311904/

---

## Change History

- **2026-06-13**: Initial documentation.
- **2026-11-25**: B10 review — Musket 1.1 source read in full; implementation replaced by a port of `ParaCorrect` (two-sided stage = leftmost/rightmost probe, one correction per iteration; opt-in canonical counting, aggressive and voting stages); transcription oracle 3000/3000.

## R1-WP4 addendum (2026-11-25): non-ACGT rule (A2-5)

Source re-opened (musket-1.1.tar.gz already in the scratchpad): `kmer.cpp` `Kmer::encode[128]` — entries for 'A'/'a' = 0, 'C'/'c' = 1, 'G'/'g' = 2, 'T'/'t' = 3, every other ASCII code = `NBASE` = 0 (A); `kseq.cpp` upper-cases the read (`toupper`). Musket therefore sees every non-ACGT symbol as A in counting and in every k-mer lookup (`selectAllMutations` enumerates the other three bases cyclically from the original code, here A), while the read string itself is only rewritten at corrected positions.

Implemented: `FoldToAcgt` (shared with `AssembleDeBruijn`, Velvet read rule) before spectrum construction and correction; a base no stage assigns keeps its upper-cased input symbol (an assigned base keeps the assigned value even if it equals A — tracked per position as Musket writes the position). Previous behaviour (deviation (c) of the 2026-11 note) kept non-ACGT symbols as their own spelling and offered A as a candidate; that is replaced.

Reference numbers: genome `ACGTTGCAAGCTTGACCGTAGGATC` x 6 plus one variant read, k = 7, cut-off 3, Musket options: `...GCNAGC...` (N at idx 7, genome base A) -> unchanged (N kept); N at idx 15 (genome C) -> `ACGTTGCAAGCTTGACCGTAGGATC`; `r` at idx 5 -> G, U at idx 12 -> T, lower-case prefix upper-cased, K at idx 7 (genome A) -> kept. Random differential vs the Musket stage 1-3 transcription (`musket_oracle.py`) with the A-encoding: 375 cases per seed, all identical (first run found the "assigned but equal to A" edge, now tracked per position).

Harness: `tools/review/oracles/B10/wp4_oracle.py OUT.json 1500 SEED` writes cases with the expected values; a small console project (project references to Seqeron.Genomics.Alignment/Chromosome, scratch only) runs the C# side on the same JSON and `compare_wp4.py` compares. Seeds 20261125, 7, 8, 9, 10, 11, 12 (~7125 cases each: 1500 DBG, 375 CORRECT, 1500 STATS/GAPS, 1500 auN/auNG, 1500 BWA trim, 750 scaffold): all identical.

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

New wrappers `kmer_multiplicity_histogram` (`BuildKmerMultiplicityHistogram`) and `estimate_kmer_cutoff` (`EstimateKmerCutoff`, from reads or a histogram) expose the Musket default cut-off (`-minmulti -1`) that `error_correct_reads` applies when `minKmerFrequency` is omitted. Asserted values are the Musket oracle values of `musket_cutoff_oracle.py` recorded above (ACGTACGTAC x4 + TTTTTGGGGG x2, k = 4: histogram [0,0,3,0,2,0,0,0,2,0,0,0], cut-off 4; histogram [0,0,5,4,3,2,6,1] -> 6; short histogram -> 3).

## R1-WP21 addendum (2026-12-03): Musket `-maxtrim` and `-multik` (A9-4)

Sources opened (musket-1.1.tar.gz, already downloaded in R1-WP8; no third-party code built or run): `voting.cpp isTrimmable` (read in full), `main.cpp` (per-read loop at both `keepOrder` branches: `ParaCorrect` for `ikmer = 0..klist.size()-1`, `break` at the first `true`; then, if `!errorFree && maxTrim > 0`, `isTrimmable(kmaps[0], k = klist[0], watershed[0], ..)` and `memmove` to the longest region), `option.cpp` (`-multik`: `opt.enableMK`; without it only the first `-k` is used; explicit `-k` values iterate `kmerSizes.rbegin()` = largest first; default multik list 21 then 23; in multik mode `opt.watershed` = -1 for every k, i.e. the per-k estimate, the `-minmulti` value is ignored), `option.h` (`maxTrim = 0`), `paracorrect.cpp ParaCorrect`.

**isTrimmable semantics:** k-mers 0..L-k are classified trusted (`mult >= watershed`); consecutive trusted k-mers form runs; the longest run (compared in k-mers, first longest wins on ties) is kept, extended by k to bases (`region.second += k`); the read is cut to `[first, last+k)` only when `L - kept <= maxTrim`, otherwise left whole; no trusted k-mer (or L < k) -> not trimmed. It runs on the corrected read with the first k-mer size's spectrum, only when ParaCorrect returned false.

**Defect found while porting (F-draft):** `ParaCorrect` returns true not only for a read whose k-mers are all trusted but also when the voting stage's maximum vote is 0 (`voteErroneousRead` returns 0 when no untrusted k-mer has a trusted single-base alternative). The C# stage loop continued after such a vote (output unchanged, but no information on Musket's return value); it now stops there as Musket does (`VoteAndFix` returns false for maxVote = 0). Output of the non-trimming corrector is unchanged (3000 + 2625 prior oracle cases); the return value is what `-maxtrim` consumes (a read Musket reports error-free is never trimmed).

Implemented as options on `ErrorCorrectReads`: `ErrorCorrectionOptions.MaxTrim` (default 0 = off) and `MultiKmerSizes` (default null = off; sizes applied in the listed order, duplicates ignored, per-k estimated cut-off, explicit cut-off ignored as in Musket, `MaxTrim` uses the first size). Code: `SequenceAssembler.ErrorCorrectionTrimMultiK.cs` (`MusketCorrector.TryTrim`, `ErrorCorrectMultiKTrim`); the spectrum, histogram, cut-off estimate and `ParaCorrect` port are the existing canonical implementations.

Oracle: `tools/review/oracles/B10/wp21_musket_trim_multik_oracle.py` (transcription of `isTrimmable` + the main loop on the `musket_oracle.py` ParaCorrect transcription; imported unchanged, only ParaCorrect's boolean is re-exposed); harness `wp21_harness.cs.txt`. Seeds 1..6 x 500 random cases (k 3..12, 1..3 sizes, maxtrim 0/1/3/8/40, cut-off auto/2/3/4, maxiter 1/2/10, maxerr 0/1/4, N noise, both strands): 3000/3000 equal (about 1000 trim-changing and 1000 multi-size cases). Reference numbers (k = 4, cut-off 3): see tests `MaxTrim_*` (removed 3 bases at `-maxtrim 40`, kept whole at 1; 5-base cut allowed at 5, not at 4); multik [4,6] result differs from both single-k runs (`MultiK_AppliesTheSizesInOrder_*`).


## R1-WP21b addendum (2026-12-04): Quake q-mer correction (A9-6)

Sources opened (raw.githubusercontent.com/davek44/Quake, master, neutral User-Agent; read only, nothing compiled or run): `src/count-qmers.cpp` (`CountMers`: weight `max(.25, 1-10^(-(q-scale)/10))` per base, incremental product, N buffer, `quality > .0001`, lexicographically smaller of k-mer / reverse complement, `%f` output), `bin/cov_model.py` (`model_q_cutoff`, 30000 random counts; `--ratio` 200), `bin/cov_model_qmer.r` (est.cov with the 1.5 peak/valley stop, mixture model, `optim(..., method="BFGS", maxit=1000)`, `error.max`, 0.01 grid `cutoff`), `src/correct.cpp` (options, `learn_errors`, `regress_probs`, `correct_reads`, `output_read`: Phred-2 marking, `-l`, `-u`), `src/Read.cpp` (`correct`, `correct_cc` thresholds, `error_region`, `error_region_chop`, `check_trust`, `quality_quicksort`), `src/edit.cpp` (`quick_trim`), `src/bithash.cpp` (`tab_file_load`: `count >= cutoff`, both strands, AT/GC prior), `bin/quake.py` (pipeline), plus the paper's description (Kelley et al. 2010).

**Reference numbers.** (1) R `optim` BFGS = `vmmin`: the transcription on Rosenbrock from (-1.2, 1) returns par (0.9998044332, 0.9996083806), value 3.827383e-08 — R's documented `optim(c(-1.2,1), fr, method="BFGS")` output (0.9998044 0.9996084, 3.827383e-08); a first transcription with a wrong BFGS update term stalled at value 0.14, which this check caught. (2) Special functions of the oracle are scipy's (`zeta`, `gammainc`, `gamma.pdf`), the C# implements Euler-Maclaurin ζ, series / Lentz incomplete gamma, Lanczos lgamma. (3) Model fits, 3 simulated data sets (9941 / 5813 / 11559 q-mers): oracle cut-offs 3.19 / 3.61 / 1.67, p.e .751 / .746 / .787, u.v 27.16 / 27.33 / 14.87 — C# agrees within the test tolerances (cut-off ±0.011, nll rel 1e-4, p.e ±5e-3, u.v ±0.05). (4) 40 correction cases (k 8-11, ~100-200 reads, 1877 corrected bases, 57 trimmed reads in the corpus) — C# output sequences, qualities, indices and trusted-k-mer counts equal the oracle for every read (test `MatchesOracle_AllCases`).

**Limits of the independence.** The oracle is a second transcription of the same C++/R, not a run of Quake or R (running downloaded code is not allowed here); R itself is not installed, so VGAM `dzeta` is taken as x^-(p+1)/ζ(p+1) (the VGAM definition) with scipy's ζ.

**Assumptions recorded:** min_count of `count-qmers` (declared outside the files read) is taken as 0 (all q-mers kept); `bin/cov_model_qmer.r` is the model of the default (q-mer) mode, `cov_model.r` (integer counts, `--int`) is not ported.


## R2-WP2 addendum (2026-12-04)

Duplication sweep F270-F274: see the R2-WP2 addendum in `ASSEMBLY-DBG-001-Evidence.md` (scipy reference numbers for `StatisticsHelper.LogGamma/Erfc/RegularizedGammaP/Q/GammaDensity`, canonical k-mer / span k-mer helpers, ASCII folds, shared IUPAC helpers). Touches this unit: Quake `QuakePGamma`/`QuakeDGamma`/log-gamma, canonical q-mer key, `ToUpperAscii` read decode.

## R2-WP6 addendum (2026-12-04): MCP exposure of the Quake building blocks (A19-26) — F314

`SequenceAssembler.CountQmers` and `EstimateQuakeCutoff` (sources and oracle of R1-WP21b unchanged: Quake `count-qmers.cpp`, `cov_model_qmer.r`, R `optim` BFGS) are exposed as Alignment MCP tools `count_qmers` (canonical k-mers ordered ordinally, counts as the library) and `estimate_quake_cutoff` (the fitted model record); `GenomeAssemblyAnalyzer.AnalyzeReferenceAlignments` as Chromosome tool `analyze_reference_alignments` (the QUAST analysis of R1-WP26 for supplied alignments; no new numerics). Wrappers only validate null and otherwise let the library raise `ArgumentNullException` / `ArgumentOutOfRangeException` / `ArgumentException` / `InvalidOperationException` unchanged. Binding tests compare with the library values (ACGT, k = 2, Q40: AC 2 x 0.9999^2 = 1.9996, CG 0.9998).


## R3-WP2 addendum — F342 (A20-3) — `ErrorCorrectReads(reads, k, cutoff)` default = Musket preset

Musket 1.1 `option.cpp` / `main.cpp`: all three stages run by default with `-maxiter 2 -maxerr 4` over canonical k-mers (musket-1.1, already opened); oracle `musket_oracle.py` rows "Musket" pin the preset. The 3-argument overload now equals `ErrorCorrectionOptions.Musket`; `ErrorCorrectionOptions.TwoSided` (stage 1 only) is explicit. MCP `musket` default false -> true.


## R4-WP11a addendum (2026-12-05) — Quake `--gc` and `--int` (A21-38) — F550, F551

Sources opened (raw.githubusercontent.com, neutral User-Agent `Seqeron-review/1.0`, read only, nothing compiled or run): davek44/Quake `bin/quake.py` (options `--int`, `--gc`, `--ratio`; `main()` branch `count_kmers` -> `cov_model.model_cutoff` / `model_q_gc_cutoffs(ctsf, 15000, ratio)` / `model_q_cutoff`; `correct ... -a cutoffs.gc.txt`), `bin/cov_model.py` (`model_cutoff`: histogram file `kmers.hist` of non-empty bins; `model_q_gc_cutoffs`: AT bins 1..k-1, `count_at`, the extreme bins repeated for AT 0 and k, `cutoffs.gc.txt`), `bin/cov_model.r` (integer model: `est.cov` over histogram rows, Pareto error through VGAM `ppareto(1:(max.cov+1), 1, shape.e)`, histogram-weighted log-likelihood, `optim(method = "BFGS", maxit = 5000)`, `cut = min((1:40)[cutoffs(p) < ratio.goal])`), `bin/cov_model_qmer.r` (unchanged), `src/count-kmers.cpp` (`CountMers`: weight 1, canonical `f < r`, non-ACGT buffer), `src/correct.cpp` (`-a`, `load_AT_cutoffs` requires k+1 values) and `src/bithash.cpp` (`tab_file_load` with a cut-off vector: `count >= boundary[count_at(kmer)]`). Not opened: VGAM source (`ppareto` taken as 1 - (scale/q)^shape for q > scale from its documentation; independent of the oracle).

**F550** (opt-in feature) `QuakeOptions.PerAtCutoffs` / `AtCutoffs` / `GcModelSampleSize`, `EstimateQuakeCutoffPerAt`, `QuakeResult.AtCutoffs`: per AT-count cut-offs (`--gc`). Each cut-off is rounded to 7 significant digits as R's `cat` writes `cutoffs.gc.txt`; a model cut-off of the normal path is rounded the same way before `count >= cutoff` (`cutoff.txt` is a text file). Sampling is the deterministic evenly spaced subsample of the existing path (`random.sample` in `cov_model.py`).
**F551** (opt-in feature) `QuakeOptions.IntegerCounts`, `CountKmersQuake`, `EstimateQuakeCutoffInteger`: `--int` (integer counts and the `cov_model.r` model). Faithful quirks: `est.cov` returns a row index of the non-empty-bin histogram and has no 1.5 peak-height test; the likelihood has no bound on p.e; `NA` / `Inf` cut-offs (histogram ending before coverage 40, no ratio below the goal) are R failures and throw `InvalidOperationException`. `--gc` with `--int` is rejected (Quake's `--gc` branch reads a `cutoffs.gc.txt` that the `--int` branch never writes).

Oracle numbers (`quake_gc_int_oracle.py`, independent transcription; R's BFGS `vmmin`, `dzeta`, the q-mer model and the correction engine come from `quake_oracle.py`, validated in F190): 24 integer-counting cases equal; 40 integer-model histograms - 26 fits (20 well-posed ones equal to 6 significant digits in the negative log-likelihood, p.e and u.v; the 6 degenerate ones, where BFGS leaves p.e in (0, 1) or u.v > 0 on the unbounded surface, end at different points of a flat valley with the same cut-off 1) and 14 R failures (`non-finite finite-difference value`), failures equal in all 14; 14 per-AT spectra (k = 7, 8256 canonical k-mers each; 13 fits within 0.011, 1 R failure `no reliable peak` equal); 60 correction runs with explicit per-AT cut-offs and 40 with integer counts and an explicit cut-off equal read by read (3185 reads output, > 300 corrected, trimmed and removed reads exercised). Independence limit: second transcription, not a run of Quake/R (R not installed).

MCP: `error_correct_reads_quake` (`perAtCutoffs`, `integerCounts`, `atCutoffs`, `gcModelSampleSize`; result `atCutoffs`), `count_qmers` (`integerCounts`), `estimate_quake_cutoff` (`integerCounts`, `kmers` = per-AT mode; result `atCutoffs`). Tests: `SequenceAssembler_QuakeGcInt_Tests` (10), `QuakeGcIntToolsTests` (3).

## R17-WP5 (2026-12-21): real jellyfish 2.3.1 and KMC 3.2.4 k-mer tables (A23-9, F1360)

Distro packages `jellyfish 2.3.1-3build1` (pre-installed) and `kmc 3.2.4+dfsg-1` (apt, user-approved). Generator `tools/review/oracles/B10/kmer_counters_real_oracle.py` (seed 1711): 150 multi-record FASTA inputs (random ACGT, repeats, reverse-complemented copies, reads shorter than k, N / IUPAC / U / `-` / lower-case symbols), k in {1,2,3,4,5,7,11,13,15,17,21,25,29,31}, canonical and forward counting, count bounds (`jellyfish count -L/-U`, `kmc -ci/-cx`, with `-cs1000000` so KMC does not saturate at 255); frozen as `kmer_counters_real_oracle.jsonl.gz` (10,964 k-mer rows per tool). Both tools produce identical tables on all 150 inputs (a check of the oracle itself). `KmerAnalyzer.CountKmers(read, k, new KmerCountingOptions(Canonical, AcgtOnly: true))` summed over the reads and bounded to `[lower, upper]` equals both tables k-mer for k-mer and count for count (`KmerAnalyzer_RealCounters_Tests`). The earlier exploratory Jellyfish run (F904, 20 inputs, no corpus) is now frozen and extended by KMC. No defect; `BuildKmerSpectrum`, `ErrorCorrectReads` and the QC completeness spectra delegate to these counters.

## R24c addendum (F2276)

MCP `correct_reads_bayes_hammer` takes `libraries` (several libraries, one k-mer index; `CorrectReadsBayesHammerLibraries`). Checked through the tool on row 0 of `spades_hammer_libs_real` (real `spades.py` 3.15.5): per-library corrected read counts equal the real `corrected/*.cor.fastq` files and the reads equal the library method (full read-by-read equality is `SequenceAssembler_BayesHammerLibrariesReal_R16WP12_Tests`).

## B10 P31 (2027-01-01): invalid and extreme inputs of the Quake cut-off fit (A22b-5)

`EstimateQuakeCutoff` raised `IndexOutOfRangeException` for a count of -1 and allocated one histogram bin per unit of the largest count (1e9: no answer). Counts must now be finite and in
[0, 2^31 - 3], `sampleSize` >= 1 (`ArgumentException`). The histogram of `est.cov` and the error-component bins of `cov_model_qmer.r` / `cov_model.r` are computed for occupied bins only
(same floating-point operations); one 1e9 count added to a data set leaves the fitted model identical, as the script drops counts above 1.25 * 30 * est.cov.

## B10 audit p43 — extreme numeric arguments

- `ErrorCorrectReads` with `kmerSize` 2^30 / `int.MaxValue` allocated four k-sized work buffers; they are now bounded by the longest read (output unchanged).
- Quake `quick_trim` summed `TrimQuality - q` in `int`: with `-t` = `int.MaxValue` the sum wrapped. Now 64-bit; equal to `-t 1000000`.
- `EstimateQuakeCutoffPerAt(empty, k = int.MaxValue)` allocated k + 1 bins before reporting the empty sample.
