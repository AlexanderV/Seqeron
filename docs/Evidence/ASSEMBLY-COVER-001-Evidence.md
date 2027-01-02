# Evidence Artifact: ASSEMBLY-COVER-001

**Test Unit ID:** ASSEMBLY-COVER-001
**Algorithm:** Coverage (Depth) Calculation — per-base sequencing depth over a reference
**Date Collected:** 2026-06-13

---

## Online Sources

### Illumina — "Sequencing Coverage for NGS Experiments"

**URL:** https://sapac.illumina.com/science/technology/next-generation-sequencing/plan-experiments/coverage.html
**Accessed:** 2026-06-13 (fetched via WebFetch)
**Authority rank:** 2 (official vendor specification / standard usage)

**Key Extracted Points:**

1. **Coverage definition:** Retrieved text: "Next-generation sequencing (NGS) coverage describes the average number of reads that align to, or 'cover,' known reference bases." Coverage / sequencing depth = average number of reads covering each reference base.
2. **Average-coverage formula:** The page presents the Lander-Waterman formula **C = LN / G**, where **C** = coverage, **L** = read length, **N** = number of reads, **G** = haploid genome length. It is "a method for computing genome coverage."

### Daniel E. Cook — "Calculate Depth and Breadth of Coverage From a bam File"

**URL:** https://www.danielecook.com/calculate-depth-and-breadth-of-coverage-from-a-bam-file/
**Accessed:** 2026-06-13 (fetched via WebFetch)
**Authority rank:** 3 (reference-implementation / established workflow over samtools output)

**Key Extracted Points:**

1. **Depth of coverage:** Retrieved text states depth and coverage "refer to the same thing, the average number of reads aligned to an individual base." Computed as **Sum of Depths / genome size** (or contig length per chromosome).
2. **Per-base depth:** measured via `samtools depth` as "the number of reads aligned over a given base."
3. **Breadth of coverage:** "the percentage of the genome with aligned reads to it," computed as **Bases Mapped / genome size**, a fraction representing the proportion of bases with at least one aligned read.

### Metagenomics Wiki — "SAMtools: get breadth of coverage"

**URL:** https://www.metagenomics.wiki/tools/samtools/breadth-of-coverage
**Accessed:** 2026-06-13 (fetched via WebFetch)
**Authority rank:** 3 (established bioinformatics tooling documentation)

**Key Extracted Points:**

1. **Per-base depth:** "the number of reads mapping to a specific reference position."
2. **Breadth of coverage:** "percentage/fraction of reference bases covered by at least one read" (example: 32,876 covered bases / 45,678 total = 0.719×).
3. **Average depth:** "total bases mapped / reference length" = "sum of per-base depths / genome size."

### Predicting the Number of Bases to Attain Sufficient Coverage (Daley et al.) — PMC7398442

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC7398442/
**Accessed:** 2026-06-13 (fetched via WebFetch, after 301 redirect from ncbi.nlm.nih.gov)
**Authority rank:** 1 (peer-reviewed, restates the Lander-Waterman model)

**Key Extracted Points:**

1. **Lander-Waterman assumption:** Retrieved text: "the basic statistical assumption of the Lander/Waterman model is that reads are generated uniformly at random from the genome. Under this assumption, for each site in the genome, the number of reads that cover this site can be approximated by a Poisson distribution, where the Poisson rate λ is estimated by average sequencing depth."
2. **Sufficient coverage:** "a site as having sufficient coverage if the site is covered by at least r reads."

### Lander & Waterman (1988) Poisson model (via search-retrieved restatement)

**URL:** Search results for "Lander Waterman 1988 Genomics genomic mapping by fingerprinting random clones Poisson coverage" and "probability that a base is not covered e^-c gaps" (WebSearch; primary: Genomics 3:231-239).
**Accessed:** 2026-06-13 (WebSearch summary; primary not directly fetchable as full text in this session)
**Authority rank:** 1 (primary paper) / 4 (the retrieved restatement)

**Key Extracted Points:**

1. **Gap probability:** Retrieved text: "The probability that any given base in a sequence is not sequenced can be calculated by the equation **P = e^−m**, where m is the fold coverage." Worked numbers: 1× → e^−1 = 0.37 (≈37% uncovered); 5× → e^−5 = 0.0067.
2. **Breadth complement:** "The complementary probability (**1 − e^−c**) represents the probability that a base is covered at least once."

---

## Documented Corner Cases and Failure Modes

### From samtools / Metagenomics Wiki / Daniel Cook

1. **Position with zero overlapping reads:** depth at that reference position is 0 (it does not contribute to breadth-covered bases).
2. **Read extending past reference end:** only the overlapping portion of a read contributes to per-base depth (clipping at the reference boundary).
3. **Uncovered genome → breadth 0, average depth 0:** when no read aligns, every per-base depth is 0; average depth = 0 and breadth = 0.

### From Lander-Waterman / PMC7398442

1. **Highly variable coverage:** the uniform-Poisson expectation (mean ≈ C) holds only under uniform random read placement; observed per-base depth can deviate. This is a modeling caveat, not an arithmetic rule — the per-base depth array itself is exact regardless.

---

## Test Datasets

### Dataset: Hand-constructed exact-placement example (per-base depth)

**Source:** Definition from samtools / Metagenomics Wiki (per-base depth = number of reads covering each position); deterministic by construction.

Reference `ACGTTGCAAT` (length 10). Reads are distinct 5-mer substrings, each matching uniquely, so placement is unambiguous; per-base depth = count of reads spanning each position.

| Parameter | Value |
|-----------|-------|
| Reference | `ACGTTGCAAT` (len 10) |
| Read 1 | `ACGTT` aligns at pos 0 → covers [0,5) |
| Read 2 | `TTGCA` aligns at pos 3 → covers [3,8) |
| Read 3 | `GCAAT` aligns at pos 5 → covers [5,10) |
| Expected depth array | `[1,1,1,2,2,2,2,2,1,1]` |
| Total bases mapped (Σ depth) | 15 |
| Average depth (Σ/G) | 15/10 = 1.5 |
| Breadth (covered ≥1× / G) | 10/10 = 1.0 |

### Dataset: Lander-Waterman gap/breadth sanity (Poisson)

**Source:** Lander & Waterman (1988); P(uncovered) = e^−c; breadth = 1 − e^−c.

| Parameter | Value |
|-----------|-------|
| c = 1× | P(uncovered) = e^−1 ≈ 0.3679; breadth ≈ 0.6321 |
| c = 5× | P(uncovered) = e^−5 ≈ 0.006738 |

(Used as a property/derivation check, not asserted against the deterministic per-base depth array which is exact.)

---

## Assumptions

1. **ASSUMPTION: Mapping model for read placement** — The unit signature is `CalculateCoverage(reference, reads, minOverlap)`; the sources define depth given an *alignment*, but do not prescribe how an aligner places a read. The repository uses an ungapped best-match scan requiring ≥ `minOverlap` matching characters (`FindBestAlignment`). This placement rule is implementation-level (it determines *where* a read maps, not the depth-counting arithmetic). The depth-counting arithmetic (per-base = number of placed reads spanning the position; clip at reference end) is fully source-defined. Tests therefore use exact-match reads where placement is unambiguous, isolating the source-defined counting rule.

---

## Recommendations for Test Coverage

1. **MUST Test:** Per-base depth array equals the count of reads spanning each position for unambiguous exact-match placements. — Evidence: samtools / Metagenomics Wiki ("number of reads mapping to a specific reference position").
2. **MUST Test:** ~~Read extending past reference end contributes only its overlapping portion (boundary clipping).~~ Superseded 2026-11-25: placement is end-to-end (Bowtie 2 default `--end-to-end`, no soft clipping), so a read never overhangs; a read longer than the reference does not align (M4).
3. **MUST Test:** Unmatched read (below `minOverlap`) contributes 0 to all positions. — Evidence: a read that does not align does not add depth (samtools depth semantics).
4. **MUST Test:** Empty reads list → all-zero depth array of reference length. — Evidence: no aligned reads → every per-base depth 0 (Daniel Cook / Metagenomics Wiki).
5. **SHOULD Test:** Average depth = Σ(per-base depth) / reference length on the worked dataset (1.5). — Rationale: Daniel Cook "Sum of Depths / genome size."
6. **SHOULD Test:** Breadth = (# positions with depth ≥ 1) / reference length on the worked dataset (1.0). — Rationale: Metagenomics Wiki breadth definition.
7. **COULD Test:** Case-insensitive matching (lowercase read vs uppercase reference still maps). — Rationale: implementation normalizes case; verifies depth is placement-driven, not case-driven.

---

## 2026-11-25 review (B10, Stage A/B) — placement semantics

### Sources opened (fetched with a neutral User-Agent)

| Source | URL | Points used |
|---|---|---|
| Bowtie 2 MANUAL | https://raw.githubusercontent.com/BenLangmead/bowtie2/master/MANUAL.markdown | `--end-to-end` "requires that the entire read align from one end to the other, without any trimming (or "soft clipping")… `--end-to-end` is the default mode"; `--nofw/--norc` "Default: both strands enabled"; "Default mode: search for multiple alignments, report the best one"; equally good alignments → pseudo-random choice; MAPQ = uniqueness |
| Bowtie 2 `unique.h` | https://raw.githubusercontent.com/BenLangmead/bowtie2/master/unique.h | `BowtieMapq2`, end-to-end: `bestdiff == 0` (best AS = second-best AS) → MAPQ 1 or 0; `bestdiff > 0` → MAPQ ≥ 2 |
| samtools-depth(1) | https://raw.githubusercontent.com/samtools/samtools/develop/doc/samtools-depth.1 | `-a` all positions; `-Q` min MAPQ; default excludes UNMAP,SECONDARY,QCFAIL,DUP (one primary record per read counted); deletions ignored unless `-J` |
| bwa(1) | https://raw.githubusercontent.com/lh3/bwa/master/bwa.1 | samse: "Repetitive hits will be randomly chosen" (one placement per read) |

### Findings

1. **Reverse-strand reads never placed.** `CalculateCoverage("ACGGTCAATGCC", ["TTGACC"], 6)` → all 0, but `TTGACC` = revcomp(`GGTCAA`) at [2,8); Bowtie 2/BWA search both strands by default → samtools depth `[0,0,1,1,1,1,1,1,0,0,0,0]`. Fix: overload `CalculateCoverage(reference, reads, minOverlap, includeReverseComplement, excludeMultiMapped = false)`; 3-arg overload was initially unchanged (forward only). **Round-1 audit A6-1 (WP3): default flipped** — the 3-arg overload and MCP `calculate_coverage` now search both strands (Bowtie 2 manual: `--nofw/--norc` "Default: both strands enabled"; BWA aligns both strands); forward-only is `includeReverseComplement: false` (= `--norc`). Oracle re-run (`cover_oracle.py`, pysam `samtools depth -a`): `ACGGTCAATGCC`/`TTGACC`/6 both=True → `[0,0,1,1,1,1,1,1,0,0,0,0]`, both=False → all 0; `ttgacc`+`GGTCAA` both=True → `[0,0,2,2,2,2,2,2,0,0,0,0]`; `ACGTACGTAC`/[`ACGTA`,`GTACG`]/5 both=True → `[1,1,2,2,2,1,1,0,0,0]`, both=True + `-Q 2` → all 0 (GTACG revcomp `CGTAC` hits loci 1 and 5), both=False + `-Q 2` → `[0,0,1,1,1,1,1,0,0,0]`.
2. **No multi-mapping handling.** Equal-best reads were silently counted at the leftmost locus with no way to apply the standard MAPQ filter. Default unchanged (Bowtie 2 reports one alignment); opt-in `excludeMultiMapped` drops reads whose best Hamming distance occurs at > 1 distinct start (both strands pooled) = `samtools depth -Q 2` over Bowtie 2 MAPQ. `ACGTACGTAC`, [`ACGTA`,`GTACG`], 5 → `[0,0,1,1,1,1,1,0,0,0]`.
3. **minOverlap ≤ 0 placed reads with zero matching bases.** `("AAAA", ["GGGG"], 0)` → `[1,1,1,1]`. Now `ArgumentOutOfRangeException` for minOverlap < 1 (ASSEMBLY-OLC-001 F4 precedent); null read element → `ArgumentException` (was `NullReferenceException`).
4. **Doc/code mismatch (clipping).** XML doc and this Evidence claimed overhanging reads are clipped; the scan never placed an overhanging read (clip branch dead). Doc corrected to Bowtie 2 end-to-end semantics; dead branch removed.
5. **Duplication.** Private `FindBestAlignment` (char-loop max-matches scan) = `ApproximateMatcher.FindBestMatch` (leftmost min Hamming, case-insensitive) → removed; placement now delegates to `FindBestMatch`/`FindWithMismatches`; RC via Core `TryGetReverseComplement`. MCP `calculate_coverage` delegates (new optional `includeReverseComplement`, `excludeMultiMapped`).

### Numeric oracle

`pysam` 0.24.1 (pip) `samtools depth -a` (with `-Q 2` for `excludeMultiMapped`) over SAM records written by an independent Python placement oracle (flag 16 + reverse-complemented SEQ for reverse-strand hits, MAPQ 0 for equal-best multi-locus reads else 42, CIGAR `<L>M`). 14 hand cases + 2000 random cases (seed 2026; reads = mutated/reverse-complemented/lower-cased reference windows or random, minOverlap 1–6, both flags random): C# result equal on **2014/2014**, and the 3-arg overload equal on every forward-only, non-excluding case. Hand cases (locked in unit tests):

| reference | reads | minOverlap | RC | excl | samtools depth -a |
|---|---|---|---|---|---|
| ACGTACGTAC | ACGTA, GTACG | 5 | F | F | 1,1,2,2,2,1,1,0,0,0 |
| ACGTACGTAC | ACGTA, GTACG | 5 | F | T | 0,0,1,1,1,1,1,0,0,0 |
| ACGGTCAATGCC | TTGACC | 6 | F | F | 0×12 |
| ACGGTCAATGCC | TTGACC | 6 | T | F | 0,0,1,1,1,1,1,1,0,0,0,0 |
| ACGGTCAATGCC | ttgacc, GGTCAA | 6 | T | F | 0,0,2,2,2,2,2,2,0,0,0,0 |
| TTACGTTT | ACGT | 4 | T | T | 0,0,1,1,1,1,0,0 |
| AAAAAAAAAA | AAAAA | 5 | F | T | 0×10 |
| AAAAAAAAAA | AAAAA | 5 | F | F | 1,1,1,1,1,0,0,0,0,0 |
| GATTACAGATTACA | GATTAC | 6 | T | T | 0×14 |
| CCCCAGGTCTTTT | AGCTCT | 5 | F | F | 0,0,0,0,1,1,1,1,1,1,0,0,0 |
| CCCCAGGTCTTTT | AGCTCT | 6 | F | F | 0×13 |
| ACGTTGCAAT | ACGTT, TTGCA, GCAAT | 5 | T | F | 1,1,1,2,2,2,2,2,1,1 |
| GGGAAACCC | TTTCC | 4 | T | T | 0,1,1,1,1,1,0,0,0 |

Oracle code (`python3 -I cover_oracle.py cases.json 2000`):

```python
"""Independent oracle for ASSEMBLY-COVER-001.
Placement: Bowtie2-style end-to-end ungapped (no soft clip), min Hamming, leftmost, forward kept on ties,
optional --norc off (both strands); MAPQ 0 when best score attained at >1 distinct locus (bowtie2 unique.h
BowtieMapq2: bestdiff==0 -> MAPQ<=1). Depth: real samtools depth (pysam) -a, with -Q 2 for excludeMultiMapped.
"""
import json, os, random, sys, tempfile
import pysam

COMP = str.maketrans("ACGTacgt", "TGCAtgca")
def rc(s): return s.translate(COMP)[::-1]
def ham(a, b): return sum(x != y for x, y in zip(a, b))

def hits(ref, q):
    return [(ham(ref[p:p+len(q)], q), p) for p in range(len(ref) - len(q) + 1)]

def place(ref, read, minov, both):
    R, Q = ref.upper(), read.upper()
    if not R or not Q or len(Q) > len(R): return None
    f = hits(R, Q); bf = min(f)            # (dist, pos) -> leftmost among min
    best, strand = bf, 0
    r = hits(R, rc(Q)) if both else []
    if r:
        br = min(r)
        if br[0] < bf[0]: best, strand = br, 16
    if len(Q) - best[0] < minov: return None
    loci = {p for d, p in f if d == best[0]} | {p for d, p in r if d == best[0]}
    return best[1], strand, len(loci) > 1

def samtools_depth(ref, reads, minov, both, excl):
    d = tempfile.mkdtemp()
    sam = os.path.join(d, "a.sam")
    with open(sam, "w") as fh:
        fh.write(f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ref\tLN:{len(ref)}\n")
        for i, read in enumerate(reads):
            pl = place(ref, read, minov, both)
            if pl is None: continue
            pos, flag, multi = pl
            seq = read.upper() if flag == 0 else rc(read.upper())
            fh.write(f"r{i}\t{flag}\tref\t{pos+1}\t{0 if multi else 42}\t{len(read)}M\t*\t0\t0\t{seq}\t*\n")
    bam = os.path.join(d, "a.bam")
    pysam.sort("-o", bam, sam); pysam.index(bam)
    args = ["-a"] + (["-Q", "2"] if excl else []) + [bam]
    out = pysam.depth(*args)
    depth = [0] * len(ref)
    for line in out.splitlines():
        _, p, c = line.split("\t"); depth[int(p) - 1] = int(c)
    return depth

if __name__ == "__main__":
    cases = []
    hand = [
        ("ACGTACGTAC", ["ACGTA", "GTACG"], 5, False, False),
        ("ACGTACGTAC", ["ACGTA", "GTACG"], 5, False, True),
        ("ACGGTCAATGCC", ["TTGACC"], 6, False, False),
        ("ACGGTCAATGCC", ["TTGACC"], 6, True, False),
        ("ACGGTCAATGCC", ["ttgacc", "GGTCAA"], 6, True, False),
        ("TTACGTTT", ["ACGT"], 4, True, True),
        ("AAAAAAAAAA", ["AAAAA"], 5, False, True),
        ("AAAAAAAAAA", ["AAAAA"], 5, False, False),
        ("GATTACAGATTACA", ["GATTAC"], 6, True, True),
        ("CCCCAGGTCTTTT", ["AGGTCT"], 5, True, False),
        ("CCCCAGGTCTTTT", ["AGCTCT"], 5, False, False),
        ("CCCCAGGTCTTTT", ["AGCTCT"], 6, False, False),
        ("ACGTTGCAAT", ["ACGTT", "TTGCA", "GCAAT"], 5, True, False),
        ("GGGAAACCC", ["TTTCC"], 4, True, True),
    ]
    for ref, reads, mo, b, e in hand:
        cases.append(dict(reference=ref, reads=reads, minOverlap=mo, rc=b, excl=e,
                          depth=samtools_depth(ref, reads, mo, b, e)))
    rng = random.Random(2026)
    for t in range(int(sys.argv[2]) if len(sys.argv) > 2 else 400):
        g = rng.randint(1, 24); ref = "".join(rng.choice("ACGT") for _ in range(g))
        reads = []
        for _ in range(rng.randint(0, 5)):
            L = rng.randint(1, g + 2)
            if rng.random() < 0.6 and L <= g:
                s = rng.randint(0, g - L); rd = ref[s:s+L]
                if rng.random() < 0.4: rd = rc(rd)
                rd = "".join(c if rng.random() > 0.1 else rng.choice("ACGT") for c in rd)
            else:
                rd = "".join(rng.choice("ACGT") for _ in range(L))
            if rng.random() < 0.2: rd = rd.lower()
            reads.append(rd)
        mo = rng.randint(1, 6); b = rng.random() < 0.5; e = rng.random() < 0.5
        cases.append(dict(reference=ref, reads=reads, minOverlap=mo, rc=b, excl=e,
                          depth=samtools_depth(ref, reads, mo, b, e)))
    json.dump(cases, open(sys.argv[1], "w"))
    for c in cases[:len(hand)]: print(c["reference"], c["reads"], c["minOverlap"], c["rc"], c["excl"], c["depth"])
```

---

## 2026-12 audit round 1, WP6 (A6-2 BowtieMapq2 `minMapq`, A6-4 samtools `-q`)

### Sources opened (neutral User-Agent `Seqeron-review/1.0`)

| Source | URL | Used for |
|---|---|---|
| bowtie2 `unique.h` | https://raw.githubusercontent.com/BenLangmead/bowtie2/master/unique.h | `BowtieMapq2::mapq` (the `--mapq-v 2` default calculator; read in full): end-to-end branch, `scPer` = perfect score (0), `scMin` = `scoreMin_.f<TAlScore>(rdlen)`, `diff = max(1, scPer − scMin)`, `bestOver = best − scMin`; no second best: 42/40/24/23/8/3/0 at `bestOver ≥ diff·(double)0.8f/0.7f/0.6f/0.5f/0.4f/0.3f`; second best: `bestdiff = ‖best|−|secbest‖` selects a 0.9…0.1/>0/0 row, `bestOver == diff` or the 0.84/0.68/0.88/0.67 tiers the value (all float literals widened to double) |
| bowtie2 `scoring.h` | …/master/scoring.h | `DEFAULT_MM_PENALTY_MAX 6`, `_MIN 2`, `COST_MODEL_QUAL`, `initPens`: `pens[q] = MN + (int)((float)min(q,40)/40.0f · (MX − MN))`; `DEFAULT_N_PENALTY 1` (constant); `DEFAULT_MIN_CONST/LINEAR (−0.6f)`; `DEFAULT_N_CEIL_LINEAR 0.15f`; `perfectScore = 0` when monotone (end-to-end) |
| bowtie2 `simple_func.h` | …/master/simple_func.h | `f<T>(x)` = `(T)max(I, min(X, C + L·x))`, truncating cast (→ `scMin = (long)(−0.6f + −0.6f·len)`, −30 for 50 bp) |
| bowtie2 `bt2_search.cpp`, `aligner_seed_policy.cpp` | …/master/ | defaults `ignoreQuals = false`, `scoreMin`, `nCeil` init (`DEFAULT_N_CEIL_CONST/LINEAR`) |
| bowtie2 `pat.cpp` | …/master/pat.cpp | reads without qualities (FASTA, BAM 0xFF) get `'I'` = Q40 → the constant-quality rule used when no `qualities` are supplied (mismatch penalty 6) |
| samtools-depth(1) | …/samtools/develop/doc/samtools-depth.1 | `-q, --min-BQ INT`: "Only count reads with base quality greater than or equal to INT" (⇒ Q < q dropped, strict `<`); `-Q, --min-MQ INT`: MAPQ ≥ INT |

### Findings (F85, F86 drafts)

* **A6-2** MAPQ was only an equal-best filter. Implemented `SequenceAssembler.BowtieMapq2(best, secondBest, readLength)` + `BowtieMinScore`, `minMapq` on `CalculateCoverage` (and MCP). Score model (ungapped end-to-end): match 0; mismatch `2 + (int)(min(Q,40)/40f·4)` (`--mp 6,2`; **Q40 constant** when no qualities, the Bowtie 2 FASTA rule; per-base Q when `qualities` given); N on either side 1 (`--np 1`, also for N = N); alignment valid iff score ≥ `scMin` and #N ≤ `(int)(0.15f·L)`; best = highest score (forward first, leftmost), second best = best valid score at another start. `minMapq = 0` keeps the legacy min-Hamming placement. `excludeMultiMapped` is kept as the equal-best shorthand: equal best/second best always gives MAPQ ≤ 1 (grid test, L = 1…150), so it equals the tie part of `-Q 2`; `minMapq: 2` additionally drops unique low-score reads (MAPQ 0/1), e.g. `GACCAGTCCATGGACTAGGG` on `TTGACCAGTCCATGGACTAGCAT` (2 mismatches, score −12 = `scMin`, MAPQ 0): kept by `excludeMultiMapped`, dropped by `minMapq: 2`.
* **A6-4** `-q` base-quality filter. Optional `qualities` (+ `minBaseQuality`, `phredOffset`, default 33) decoded by Core `QualitySequence`; bases with Q < `minBaseQuality` not counted; reverse-strand placements use the reversed quality string (SAM stores QUAL reversed with the reverse-complemented SEQ). `minBaseQuality > 0` without `qualities` throws (samtools would pass `*` qualities silently; an explicit error is safer for an API).
* Not modelled (declared; **superseded by WP20 / F113 and R3-WP2 F343: gapped end-to-end placement with `--rdg 5,3 --rfg 5,3` is the default and gapped second-best candidates are modelled**; the remaining open items are the seed-extension heuristic and paired-end MAPQ): gapped second-best alignments (gap open 5 / extend 3 would add secbest candidates), the seed-extension heuristic of real Bowtie 2 (the model scans all windows, i.e. the exhaustive best/second-best Bowtie 2 would report at `-k` large), paired-end MAPQ. **[superseded by later entries: paired-end MAPQ landed (`AlignReadPair`/`PlaceReadPairs`, F573, R8-WP2 F740-F742)]**

### Numeric oracle

* **MAPQ**: `tools/review/oracles/B10/bowtie2_mapq_ref.cpp` — the `unique.h` lines 217–218/225–332 pasted verbatim (only the `AlnSetSumm` accessors replaced by variables; compiled with g++), 10 584 (best, second best/none, L) grid points over 25 read lengths (1…250) covering 35 distinct MAPQ values (0–8, 11, 12, 14–18, 21–27, 30–40, 42); `BowtieMapq2_MatchesVerbatimBowtie2Harness_OnGrid` → 10 584/10 584. Spot values: (0, none, 50) 42; (−6, none, 50) **40** (the `(double)0.8f` threshold is 24.0000004); (−6, −6, 50) 1; (−30, −30, 50) 0; (0, −30, 50) 39; (−12, −6, 20) 5.
* **Depth**: `cover_oracle.py` (independent Python port of the score model above; MAPQ per read from the C++ harness is written into the SAM; QUAL Phred+33; pysam 0.24.1 `samtools depth -a -Q minMapq -q minBaseQuality` applies the filters itself): 36 hand cases (incl. strict `-q` boundary `+++III` at `-q 10`/`-q 11`, reverse read `I#I#I#`, Phred+64) + 600 random (seed 2026; N reads, random qualities offset 33/64, minMapq ∈ {0,1,2,3,10,20,30,40,42}, minBaseQuality ∈ {0,5,10,20,30,41}) = 636 embedded cases (`TestData/Coverage/samtools_depth_oracle.jsonl.gz`) → **636/636** (`CalculateCoverage_MatchesPysamSamtoolsDepth_Case000…635`); the oracle also asserts that every equal-best read has MAPQ ≤ 1 (True). Examples: `ACGTACGTAC`/[ACGTA,GTACG]/5 both strands `-Q 2` → all 0, `-Q 1` → `[1,1,2,2,2,1,1,0,0,0]`; `ACGGTCAATGCC`/`GGTCAA` forward `-q 6` with `I#I#I#` → `[0,0,1,0,1,0,1,0,0,0,0,0]`, `TTGACC` (reverse) → `[0,0,0,1,0,1,0,1,0,0,0,0]`.

## 2026-12 audit round 1, WP20 (A6-3 gapped / local placement, A6-5 seed index + difference array)

### Sources opened (text only, neutral User-Agent `Seqeron-review/1.0`; nothing of Bowtie 2 compiled or run)

* bowtie2 `scoring.h` (`--rdg`/`--rfg`: read gap open = `rdGapConst + rdGapLinear`, i.e. a gap of n columns costs const + n·linear = 5 + 3n; `perfectScore` = 0 monotone / `rdlen·match(30)` local; `monotone` = constant match bonus 0; `--np`, `nCeil`), `simple_func.h` (`SimpleFunc::f`: C/L/S/G = const / linear / sqrt / natural log, `(T)ret` truncation), `bt2_search.cpp` (`setupMinScores`: local minimum clamped ≥ 0, end-to-end ≤ 0; `--gbar` default 4; end-to-end forces `--ma` 0; local `--ma 2`), `aligner_seed_policy.cpp` (`DEFAULT_MIN_CONST_LOCAL` 20 / `DEFAULT_MIN_LINEAR_LOCAL` 8 = `G,20,8`), `aligner_swsse_ee_u8.cpp` (gap barrier: rows `j < gapbar || len−j−1 < gapbar` cannot be in a gap state, i.e. E/F are disabled there), `unique.h` (`BowtieMapq2::mapq`, local `else` table: 44/42/41/36/28/24/22 without second best; 40/39/38/37 and tiers 35/25/20, 34/21/19, 33/18/16, 32/17/12, 31/14/9, 11/2, 1/0 with one; uses `scoreMin_.f` unclamped), samtools-depth.1 (`-J`, `-q`, `-Q`).
* Probed with pysam 0.24.1 (`samtools depth -a`): D columns are not counted without `-J`, soft clips and I columns never; with `-J -q Q` a deleted column takes the quality of the **following** read base (`3M2D3M`, qualities `II I/# #/I II`: D dropped iff the next base is < Q).

### Findings (F113–F115 drafts)

* **F113 A6-3** — placement was ungapped, `--score-min` replaced by `minOverlap`; second best never gapped; no local mode. Implemented `ReadPlacementOptions` (Bowtie 2 end-to-end with read/reference gaps, `--local`), `SequenceAssembler.AlignRead`, `BowtieMapq2(..., options)` (local table), `BowtieFunction`, `CalculateCoverage(..., placement)`, MCP `placementMode` and penalties. Existing `SequenceAligner.SemiGlobalAlignAffine` (B09) and `OverlapAlignment.Align` (B10 WP18) were checked and **not** reused: both score with a position-independent substitution (no per-base quality penalty, no gap barrier, no local/second-best-by-exclusion, int matrix), so a small dedicated DP lives in `SequenceAssembler.GappedPlacement.cs` (cross-batch note below).
* **F114 A6-5** — `PlaceRead` scanned the whole reference for every read and the depth loop incremented per base. Pigeonhole seed index (exact; B from a knapsack over the score budget; `k ≤ 32`) with the exhaustive scan kept as the differential reference; difference array. 50 kb reference, 30 reads of 100 bases: min-Hamming `minOverlap` 95 4152 ms → 21 ms; Bowtie score path (`minMapq` 2) 5576 ms → 23 ms; gapped end-to-end 10 reads 3475 ms → 1378 ms.
* **F115** (deletion quality under `-J -q`) — a deleted column takes the quality of the following read base (htslib); documented in the code/doc and verified by the oracle (`includeDel` with `minBaseQuality` 10 cases).

### Numeric oracle

* `tools/review/oracles/B10/gapped_cover_oracle.py verify`: for 1000 random cases (reference 40–110 bases with diverged repeat copies; reads with substitutions, deletions, insertions, reverse strand, junk ends in local mode; random `--rdg/--rfg/--mp/--np/--gbar/--score-min`, qualities, `minOverlap`, `minMapq`, `excludeMultiMapped`, `minBaseQuality`, `-J`) an independent plain-Python Bowtie 2 DP (own recurrence, whole reference, no seeds/tiles) reproduces the C# score, strand, leftmost end and second-best score (cell exclusion on the C# alignment), re-scores the C# CIGAR to the same score (gap barrier clean), reproduces the MAPQ with a transcription of `unique.h` (end-to-end half checked against the verbatim-harness TSV: 10 584/10 584 points; local half = transcription only — compiling the Bowtie source was not permitted in this environment), and pysam `samtools depth -a [-J] [-Q] [-q]` over a SAM carrying the C# CIGAR equals the C# depth array: 1000/1000 cases, 2480 reads, 1485 placed, 423 with gaps, 433 local, 309 with a second-best alignment. The verified cases are embedded as `TestData/Coverage/gapped_cover_oracle.jsonl.gz`.
* `gapped_cover_oracle.py biopython`: the Python DP (uniform Q40 mismatch 6, `--rdg/--rfg 5,3`, `--gbar 1`) equals Biopython 1.88 `PairwiseAligner` (global, `end_deletion_score` 0 = free reference overhang) on 328 random cases (207 with a gap-sized penalty); the remaining 272 of 600 had no valid alignment.
* Differential tests (seed index vs exhaustive scan): 5000 + 3000 + 2000 random cases, gapped-with-gaps-disabled vs the ungapped Bowtie model 1500 cases, all identical.
* Not modelled (declared): Bowtie 2's seed-extension heuristic (the model is exhaustive), spliced/paired alignment and paired-end MAPQ, `--ignore-quals`, N-ceil constants other than `0 + fraction·L`; the N ceiling is checked on the traceback (candidates over the ceiling are discarded with their cells). **[superseded by later entries: paired alignment + paired MAPQ (F573, F740-F742), `--ignore-quals` and the `--n-ceil` forms (F724-F726) landed]**

## References

1. Illumina, Inc. (n.d.). Sequencing Coverage for NGS Experiments. https://sapac.illumina.com/science/technology/next-generation-sequencing/plan-experiments/coverage.html
2. Cook, D.E. (n.d.). Calculate Depth and Breadth of Coverage From a bam File. https://www.danielecook.com/calculate-depth-and-breadth-of-coverage-from-a-bam-file/
3. Metagenomics Wiki. (n.d.). SAMtools: get breadth of coverage. https://www.metagenomics.wiki/tools/samtools/breadth-of-coverage
4. Daley, T. et al. (2020). Predicting the Number of Bases to Attain Sufficient Coverage in High-Throughput Sequencing Experiments. PMC7398442. https://pmc.ncbi.nlm.nih.gov/articles/PMC7398442/
5. Lander, E.S., Waterman, M.S. (1988). Genomic mapping by fingerprinting random clones: a mathematical analysis. Genomics 3(2):231-239. https://doi.org/10.1016/0888-7543(88)90007-9 (primary; full text not fetched this session — Poisson gap/breadth formulas taken from retrieved restatements in refs 1 & 4 and WebSearch summaries).

---

## Change History

- **2026-06-13**: Initial documentation.
- **2026-12**: R1-WP20 — gapped/local placement, seed index, difference array (this file, WP20 section).
- **2026-11-25**: B10 review — Bowtie 2 / samtools / BWA sources, placement findings, samtools-depth oracle (2014/2014).

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

A16-2: `calculate_coverage` now exposes `nCeilFraction` (Bowtie 2 `--n-ceil`, default 0.15 = the core `ReadPlacementOptions.NCeilFraction`); new wrapper `bowtie_mapq2` (`SequenceAssembler.BowtieMapq2` + `BowtieMinScore`) exposes the MAPQ behind `minMapq`. Asserted values are the verbatim bowtie2 harness values recorded above (e.g. (0, none, 50) -> 42, (-6, -6, 50) -> 1, (0, -30, 50) -> 39, min score -30 for L = 50). N-ceiling check: a 20-base read with one N is placed with the default ceiling floor(0.15 * 20) = 3 and dropped with 0.04 (floor 0.8 = 0 < 1 N).

## R2-WP6 addendum (2026-12-04): Bowtie 2 local MAPQ table diff vs unique.h (A19-20) — F313

Source opened: `BenLangmead/bowtie2` master `unique.h` (fetched as text with a neutral User-Agent, 518 lines), class `BowtieMapq2` (the V3 calculator), `else { // Local alignment` branch: no second-best 44/42/41/36/28/24/22 at bestOver >= diff x {0.8, 0.7, 0.6, 0.5, 0.4, 0.3}; with second-best bestdiff >= diff x {0.9 -> 40, 0.8 -> 39, 0.7 -> 38, 0.6 -> 37}, then tiers bestdiff 0.5/0.4/0.3/0.2/0.1 with (bestOver == diff | >= 0.5 diff | else) = 35/25/20, 34/21/19, 33/18/16, 32/17/12, 31/14/9, bestdiff > 0 -> 11/2, bestdiff 0 -> 1/0. `tools/review/oracles/B10/bowtie2_local_mapq_oracle.py` extracts that branch from the text and transliterates it to Python by strict line regexes (unrecognised line aborts; the C++ is never compiled or run; `(double)0.8f` literals rounded to float32 as in C++), then evaluates 8200 grid points. Result: the C# local table equals the oracle on all 8200 points (30 distinct MAPQ values 0..44) — no defect; frozen as an embedded jsonl test.


## R3-WP2 addendum — F343 (A20-5) — `CalculateCoverage` default placement = Bowtie 2 gapped end-to-end

Bowtie 2 defaults `--rdg 5,3 --rfg 5,3 --mp 6,2 --score-min L,-0.6,-0.6` (`bt2_search.cpp`, `scoring.h`; opened in R1-WP20); consistent with `PlaceReadPairs` (`ReadPlacementOptions.EndToEnd`). `placement = null` -> `EndToEnd`; new `ReadPlacementOptions.Ungapped` (`PlacementMode.Ungapped`, only for CalculateCoverage) keeps the exact Hamming placement reachable. The pysam/samtools-depth corpus and the Hamming brute-force oracle were generated for the ungapped model and pass `Ungapped` explicitly. Hand-derived: a 30-base read with 1 reference base deleted costs 5+3 = 8 <= 18 (floor -0.6-0.6*30 -> -18): placed gapped with 30 M columns; ungapped cannot place it with >= 20 matches. MCP `placementMode` default 'ungapped' -> 'end-to-end'. Seed index keeps the gapped coverage tests fast (existing gapped/pysam corpora run in seconds).


## R4-WP10 addendum (2026-12-05): Bowtie 2 heuristic read search and paired-end (F570-F573), miniprot chaining (F575)

**Sources opened (fetched as text from raw.githubusercontent.com with the neutral User-Agent `Seqeron-review/1.0`; nothing compiled or run).** `BenLangmead/bowtie2` master: `random_source.h`/`.cpp`, `random_util.h`/`.cpp`, `pat.cpp` (`genRandSeed`), `read.h`, `simple_func.h`, `bt2_search.cpp` (defaults, `multiseedSearchWorker`), `aligner_seed.cpp`/`.h` (`instantiateSeeds`, `instantiateSeq`, `rankSeedHits`, `hitsByRank`, `averageHitsPerSeed`, `uniquenessFactor`, `sort1mmEe`, EEHit order), `aligner_seed_policy.cpp` (`ROUNDS`), `aligner_sw_driver.cpp`/`.h` (`eeSaTups`, `extend`, `prioritizeSATupsRands`, `RowSampler`, `extendSeeds`, `extendSeedsPaired`), `dp_framer.cpp`/`.h` (`frameSeedExtensionRect`, `frameFindMateAnchorLeftRect`/`RightRect`, `initIval`), `scoring.cpp`/`.h` (`maxReadGaps`, `maxRefGaps`, `nFilterPair`, `scoreFilter`), `aln_sink.cpp`/`.h` (`AlnSinkWrap::report`, `finishRead`, `selectByScore`, `ReportingState::areDone`/`getReport`, `AlnSinkSam::append`), `aligner_result.cpp`/`.h` (`RedundantAlns`, `AlnSetSumm`, `setFragmentLength`), `sam.cpp` (XS / flags), `pe.cpp`/`pe.h` (`peClassifyPair`, `otherMate`, `pePolicyMateDir`), `unique.h` (`BowtieMapq2` V2 incl. the `s.paired()` branch), `ds.h` (`shufflePortion`). `lh3/miniprot` master: `chain.c`, `map.c`, `mppriv.h`, `miniprot.h`, `options.c`.

**Reference numbers.** (1) `RandomSource`: seed 0 gives nextU32 = 1196430684, 2868478712, 2670634196 (python transcription = C#); `genRandSeed("read1/1","ACGTACGT","IIIIIIII",0)` = 1175157892. (2) Oracle `tools/review/oracles/B10/bowtie2_heuristic_oracle.py` (independent transcription; simulated genomes 600-2200 bp with 0-8 diverged repeats (some reverse-complemented), reads of 30-100 bp on both strands with 0-5 mismatches, one insertion or deletion, N bases, random qualities, unalignable reads): C# = oracle on 220/220 single reads (position, end, strand, CIGAR, score, second-best, MAPQ; 158 aligned, 62 unaligned) and on 180/180 pairs (122 concordant, 12 discordant, 37 unpaired, 9 unaligned: positions, CIGARs, scores, pair MAPQ, second-best pair score, TLEN of both mates, XS) — frozen as `TestData/Assembly/bowtie2_heuristic_oracle.jsonl.gz` and `bowtie2_pairs_oracle.jsonl.gz`. (3) Heuristic vs the exhaustive model on the 158 aligned reads: same score 158/158, same position + strand + score 151/158 = 95.6 % (the 7 differences are equal-score placements inside repeats, where the heuristic's pick is random by design). (4) miniprot `mp_chain`: `miniprot_chain_oracle.py` (independent transcription, float32 per operation) = C# on 140/140 simulated anchor sets (spliced / unspliced, block mode bbit 8 and nucleotide mode, noise anchors, max_skip / max_iter / bandwidth variants).

**Findings / decisions.** (a) Seed policy `-L 22 -i S,1,1.15 -N 0` and exact seed hits, (b) `extendSeeds` with `-D 15 -R 2` and the deterministic `RandomSource` prioritisation, (c) mate rescue + concordant pairing, (d) paired MAPQ are implemented as opt-in (`ReadPlacementOptions.Heuristic`, `AlignReadPair`). **The exhaustive model stays the default**: no Bowtie 2 binary exists in this environment (the sandbox refuses building downloaded code), so "reproduces Bowtie 2's reported alignment on >= 95 % of cases" cannot be measured against the real tool; the only measured agreement is against the repository's exhaustive model (95.6 % position, 100 % score). Source finding: `AlnSetSumm::init` makes `paired()` true for concordant pairs, so BOTH mates of a concordant pair get the same MAPQ (pair-level best / second-best, perfect and minimum scores summed); `bestUnchosenCScore` is the second entry of the shuffled pair list, so equal-score pairs count as a second best (MAPQ <= 1). Deviations kept (exact reason): ties between equally good DP backtraces are broken by the repository's deterministic traceback rule, Bowtie 2 draws them from `RandomSource` inside `SwAligner::nextAlignment` (the SSE `aligner_swsse_*` backtrace was not transcribed in this WP); `oneMmSearch`'s hit order is not transcribed (hits enumerated per strand/position/base, ties shuffled as in `sort1mmEe`); local mode seeds `-L 20 -i S,1,0.75`; discordant detection is the `prepareDiscordants` rule (exactly one alignment per mate).

**Not done (named for the lead):** miniprot search layer beyond chaining — `mp_idx_*` / `mp_sketch_prot` / `mp_sketch_nt4` (k-mer index of the translated genome, `-k`, `-M`, `--outs`), `mp_reg_gen_from_block`, `mp_refine_reg`, `mp_extend`, `mp_cal_max_occ`, and the opt-in `SplicedSearch.Miniprot` mode; the transcribed `ChainMiniprotAnchors` is ready to be fed by them.

## R4-WP14 addendum (2026-12-05): Bowtie 2 heuristic - `oneMmSearch` order and N rule, `SwAligner::nextAlignment` (candidates, backtrace, RNG reseed) (F654-F656)

**Sources actually opened (read as text from raw.githubusercontent.com/BenLangmead/bowtie2/master, User-Agent `Seqeron-review/1.0`):** `aligner_seed.cpp` (`SeedAligner::oneMmSearch`, `exactSweep`), `aligner_seed.h` (`EEHit`, `operator<`, `SeedResults::sort1mmEe`, `add1mmEe`), `ds.h` (`EList::sort` = `std::stable_sort`, `shufflePortion`), `bt2_search.cpp` (the `do1mmUpFront` block of `multiseedSearchWorker`, `localAlign` uses, option parsing), `aligner_sw.cpp` (`SwAligner::align`, `nextAlignment` monotone and local branches), `aligner_swsse_ee_u8.cpp` (`backtraceNucleotidesEnd2EndSseU8` in full, `gatherCellsNucleotidesEnd2EndSseU8`, the saturation rule of `alignNucleotidesEnd2EndSseU8`), `aligner_swsse_loc_u8.cpp` (`gatherCellsNucleotidesLocalSseU8`), `aligner_swsse.h` (`SSEMatrix::reportedThrough` = bit 0, `hMaskSet` bits 1-6, `eMaskSet`), `aligner_sw_nuc.h` (`DpBtCandidate`, `operator<`), `dp_framer.cpp` (`frameSeedExtensionRect`, `frameFindMateAnchorLeftRect` / `Right`: core diagonals), `aligner_sw_driver.cpp` (the `nextAlignment` loops of `extendSeeds` / `extendSeedsPaired`: alignments are pulled one at a time and reported in between), `aligner_bt.cpp`, `sse_util.h/.cpp`, `aln_sink.cpp`, `aligner_sw.h`, `aligner_bt.h`.

**Findings (defects of R4-WP10 closed).** (F654) `oneMmSearch` does not enumerate (position, base) in position order. Per strand (forward read, then reverse complement) it walks the BWT twice: the forward index right to left with the **near half = the last `len/2` bases matching exactly** and the mismatch in the far half, i.e. read positions `ceil(len/2)-1 ... 0` **descending**, then the mirror index left to right (near half = the first `ceil(len/2)` bases), positions `ceil(len/2) ... len-1` ascending; at a position the base runs A, C, G, T. The hits are added in that order and `sort1mmEe` (`std::stable_sort` by score, then `shufflePortion` of every equal-score streak) shuffles that list, so the position order decides which equal-score copy is extended first. A read with **exactly one N** is searched too: the N is its mismatch (score `-np`, an N in a near half skips that pass); R4-WP10 skipped every read with an N. Reads with two or more Ns have no 1-mismatch hit (`ns > 1`). (F655) End-to-end backtrace (`backtraceNucleotidesEnd2EndSseU8`; the 16-bit twin is identical): the random choice is compiled out (`#if 1`), the move at an H cell is the first of diagonal, H-up open, F-up extend, H-left open, E-left extend, and in an E or F state "open from H" beats "extend" (R4-WP10 preferred the extension and read gaps before reference gaps). The "branch stack" never helps: `reportedThrough` is bit 0 of the cell mask, set for every visited cell before the branch frame is pushed, so a popped branch cell is found reported-through and fails again; a path that reaches a cell passed by any earlier attempt (successful or failed) fails. `nextAlignment` gathers the last-row cells with score >= minsc (`gatherCellsNucleotidesEnd2EndSseU8`), sorts them with `DpBtCandidate::operator<` (score descending, then row descending, then **column descending**: among equal scores the right-most end cell is tried first; the exhaustive model's `GappedWindow` takes the left-most), skips a candidate whose start cell was already passed (no RNG draw) or whose score is below the current `minsc` (the value the caller passes, tightened while alignments are reported), and rejects a finished path that touches no core diagonal (`overlappedCoreDiag`: diagonal `col - row + triml` in `[corel, corer]`, seed rectangle `[maxgap, 3 maxgap]`, mate rectangles `[maxgap, width - maxgap - 1]` of `frameFindMateAnchorLeft/RightRect`) or has more than `nceil` N columns; every rejected or failed attempt has already drawn. (F656) The random stream: every attempt starts with `uint32_t reseed = rnd.nextU32() + 1; rnd.init(reseed);` and a release build ends it with `rnd.init(reseed+1)` (8-bit DP, `enable8 && minsc >= -254`; `readSse16_` is never set) or `rnd.init(reseed)` (16-bit); the stream after a DP (which also drives the next `prioritizeSATupsRands` draws, the mate order and `selectByScore` / pair-tie shuffles) is a function of the number of attempts only. The drivers pull alignments one at a time and report in between, so the DP results are produced lazily (iterator `NextAlignments` over `GappedWindow.BowtieAlignments`): a policy-fulfilled return stops the draws exactly where Bowtie 2's does. The exhaustive default model keeps its own traceback and `BestScore` rules.

**Numerics.** `bowtie2_heuristic_oracle.py` was extended (independent transcription: `one_mm_hits`; `dp_alignments` = `nextAlignment` with the candidate list, reseed, single-path backtrace, core-diagonal test; lazy mate stream in `PairCtx.anchor`) and the frozen data regenerated: `bowtie2_heuristic_oracle.jsonl.gz` 220 reads (12 % carry one N), `bowtie2_pairs_oracle.jsonl.gz` 180 pairs, new `bowtie2_ties_oracle.jsonl.gz` 150 reads across homopolymer / di- / trinucleotide repeats with 1-2 nt gaps, and `bowtie2_onemm_oracle.jsonl.gz` 140 reads whose 1-mismatch neighbours are many (a unit planted 3-12 times with one substitution each, both strands; 27 reads with one N). C# = oracle on 220/220, 180/180, 150/150, 140/140 (position, end, strand, CIGAR, score, second best, MAPQ; pairs: TLEN, XS). Sensitivity of the data (same inputs): against the R4-WP10 model 8/220 reads and 8/180 pairs change; the old position-ascending 1-mismatch order alone changes 35/140 of the 1-mismatch set; dropping the reseed alone changes 6/220, 6/180 and 6/140; the candidate / core-diagonal model changes a further 4/220, 5/180, 1/150 and 5/140 relative to a recompute-with-excluded-cells model; the E/F tie rule alone changes none of 370 cases (diagonal-first makes equal-score open/extend and E/F ties rare).

**[Superseded in part (R16-WP19): the `--local` heuristic landed in F660-F664 (next entry) and the heuristic is the default since R21b (F1520); items not named in later entries stay open.]** **Remaining (exact, Bowtie 2 side):** (1) `--local` heuristic is not implemented (`PlaceReadHeuristic` rejects local mode): it needs the local SSE DP candidate rule (`gatherCellsNucleotidesLocalSseU8/I16`: cells with `sc >= minsc`, `row >= ceil(minsc/ma) - 1`, a match whose diagonal successor is not a match, `btncand_.sort()`), `nextAlignment`'s local branch (domination by earlier candidates within `dpRows/16`, `reportedThrough`, 8-bit saturation to 16-bit), `backtraceNucleotidesLocalSseU8/I16` (stop at H = 0, soft trimming, tie rules), the local `DynProgFramer` rectangle, the local up-front hits (`oneMmSearch` with the local legality test, `exactSweep` score `len*ma`), seed policy `-L 20 -i S,1,0.75`, `Perfect = ma*len` through the tightening code, and a 120-case oracle; sources opened and mapped above, nothing of it transcribed (budget). The exhaustive model's `--local` (ma 2, soft clipping, N ceiling, `G,20,8`, local MAPQ table: oracle `bowtie2_local_mapq_oracle.py`) is unchanged and is still the only local path. (2) 16-bit end-to-end DP (`minsc < -254`, reads longer than ~420 bp at the default `--score-min`): `backtraceNucleotidesEnd2EndSseI16` was diffed against the 8-bit text and differs only in the score offset (0x7fff) and the `AlnScore` bookkeeping, so the same walk and `rnd.init(reseed)` are used (no oracle case reaches it: the oracle reads are 30-100 bp); the saturation edge of the 8-bit DP (`lrmax == 0` -> 16-bit) cannot occur while `minsc >= -254`. The checkpointed backtrace (`rdlen >= cperMinlen`, 2000+ bp reads) and `--ungapped` (`doUngapped`) are not modelled. (3) The `Heuristic` default flip stays undone (needs the real binary: container hand-off `bowtie2-cmp`). **[superseded by later entries: local heuristic landed for single reads (R5-WP1, `ReadPlacementOptions.Heuristic` with `Local`; see the later addenda of this file)]**

## R5-WP1 addendum (2026-12-05): Bowtie 2 `--local` (single reads and pairs) in the heuristic search, the default `ungappedAlign` path, redundancy cells, paired streaks and entry tightening (F660-F669)

**Sources actually opened (read as text from raw.githubusercontent.com/BenLangmead/bowtie2/master, User-Agent `Seqeron-review/1.0`):** `aligner_sw.cpp` (`SwAligner::initRef` incl. the extra reference character past the rectangle, `ungappedAlign`, `align`, `nextAlignment` local branch with `btncanddone_` domination), `aligner_swsse_loc_u8.cpp` (`buildQueryProfileLocalSseU8` bias, `alignNucleotidesLocalSseU8` column loop, saturation and `colstop`, `gatherCellsNucleotidesLocalSseU8`, `backtraceNucleotidesLocalSseU8` in full), `aligner_swsse_loc_i16.cpp` (`alignNucleotidesLocalSseI16` flags, `gatherCellsNucleotidesLocalSseI16` diffed against the 8-bit text: identical), `aligner_sw_nuc.h` (`DpBtCandidate`), `aligner_sw_driver.cpp` (`extendSeeds`, `extendSeedsPaired`: the `doUngapped && ungapped` branch, `nUgFail` / `nEeFail` / `nDpFail`, `mateStreaks_`, the tighten blocks), `aligner_result.cpp` (`RedundantAlns::makeRuns`, `runsOverlap`, `overlap`), `aligner_seed.cpp` (`exactSweep`, `oneMmSearch` local legality), `bt2_search.cpp` (`resetOptions`: **`doUngapped = true`**, `maxUg = 300`; `ARG_LOCAL`; the worker's min-score block and filters), `presets.cpp` (`sensitive-local`), `aligner_seed_policy.cpp` (local defaults `MA`, `MIN`), `scoring.cpp` / `scoring.h` (`maxReadGaps`, `maxRefGaps`, `scoreFilter`, `perfectScore`, `score`), `mask.h` (`matchesEx`), `simple_func.h` (`G` = log), `unique.h` (local `BowtieMapq2` branch), `dp_framer.cpp`, `aligner_sw.h` (`QUAL2`, `cperMinlen`). No Bowtie 2 binary was built or run; the oracle is an independent Python transcription.

**Findings.** (F660) `--local` single-read search: `SwAligner::align` for the local SSE kernels is a floor-0 DP (H = max(0, diag, E, F); E / F vetoed in the first and last `gbar` rows); the column loop stops early when a column's maximum cannot reach `minsc` even with perfect remaining columns (`colstop`; `lastsolcol` = last column with a maximum >= minsc); candidates are the cells with `H >= minsc` in rows `>= ceil(minsc/ma) - 1` (size_t wrap-around for `minsc = 0`: none) whose read character matches the reference mask while the diagonal successor does not (the successor's reference character is the real one past the rectangle, N past the reference end; a read N matches a reference N in this test, `1 << 4 & 16`), sorted by `DpBtCandidate::operator<` (score, row, column all descending). `nextAlignment` skips a candidate below the current `minsc`, one whose cell was reported-through, and one **dominated** by any earlier attempted candidate (success or failure) within `dpRows >> 4` (>= 1) rows and columns; any other draws `reseed = nextU32() + 1`, backtraces and ends with `init(reseed + 1)` (8-bit kernel) or `init(reseed)` (16-bit). The backtrace is deterministic (`#if 1`): diagonal only when the up-left H > 0, then H-up open, F-up extend, H-left open, E-left extend, E / F states open before extend; it stops at row 0 or at a cell with no valid predecessor (a fresh start: that cell is the first aligned base, the rows above are soft-trimmed), marks every visited cell reported-through at once (a failed step fails the attempt: the branch stack only holds marked cells), and the finished path must touch a core diagonal and hold at most `nceil` N columns. (F661) Local up-front hits and parameters: `exactSweep` scores an exact hit `len·ma` (the R4-WP10 constant 0 would end the search at the first hit: `score < minsc`); the 1-mismatch hit scores `(len-1)·ma + pen` and is legal only when `pos·ma + pen > 0` and `(len-1-pos)·ma + pen > 0`; `maxReadGaps` / `maxRefGaps` start from `len·ma` and a reference gap also gives up `ma`; `scoreFilter` drops a read with `len·ma < minsc`; `-L 20 -i S,1,0.75`. (F662) The 8-bit kernel saturates when a column maximum + bias >= 255 (bias = the most negative query-profile score, 6 at Q40), so reads of 125+ bases with a near-perfect alignment use the 16-bit kernel; only the RNG re-initialisation differs. (F663) `RedundantAlns` compares cells **per strand** and includes the gap cells of an alignment (row `i` covers `[left, right)` with `right = left + 1 + #read gaps after the row`; a reference-gap row does not advance the column) and excludes soft-trimmed rows; R4-WP10 compared the diagonal cells of both strands in one set (identical on the 220 / 150 / 180 frozen sets). (F664) **`doUngapped = true` is the Bowtie 2 default** (`--no-ungapped` turns it off; the R4-WP14 evidence listed `--ungapped` as an opt-in remainder): when `maxReadGaps == 0 && maxRefGaps == 0` at the current `minsc` (any read of <= 12 bases; larger reads once `--tighten` raised `minsc` above `-open`), `extendSeeds` calls `ungappedAlign` on the seed diagonal instead of the DP: end-to-end = running score >= minsc and Ns <= nceil; local = the best floored stretch (`sols > 1` returns -1 and the DP decides); `nUgFail` is its own streak (`-D`), `maxUg` = 300 a hard limit; no RNG is drawn, so the random stream of the rest of the read differs from the DP path (1/140 of the 1-mismatch set changes its winner). (F665) Paired end-to-end: `extendSeedsPaired` counts `nEeFail` (soft limit at the halved `-D`) and `mateStreaks_[i]` (a range is abandoned after 10 failed mate searches) for exact / 1-mismatch hits, and checks perfect score, then the hard limits, then the streak limits, then the mate streak (R4-WP10 checked the streaks first and had neither ee counter).

**Numerics.** `bowtie2_heuristic_oracle.py` extended (`P(local=True)`, `fill_local`, `dp_alignments_local`, `_bt_local`, `mapq_local`, `ungapped_align`, `redundancy_cells`; generators `gen_local`, `gen_local_ties`, `gen_local_onemm`, `gen_local_sat`, `gen_ungapped`, `genpairs_ee`). Frozen data and results (C# = oracle, position, end, strand, CIGAR, score, second best, MAPQ; pairs: TLEN, XS, pair second best): `bowtie2_local_oracle.jsonl.gz` 220 reads (161 aligned, 144 soft-clipped, 85 reverse, 26 with N), `bowtie2_local_ties_oracle.jsonl.gz` 150 reads over repeat genomes with 1-2 nt gaps and adapters (137 aligned, 128 soft-clipped), `bowtie2_local_onemm_oracle.jsonl.gz` 140 reads with many 1-mismatch neighbours (133 aligned, 22 with N; local legality rule and the ungapped path after tightening), `bowtie2_local_sat_oracle.jsonl.gz` 130 reads of 125-170 bases (96 DPs saturate the 8-bit kernel), `bowtie2_ungapped_oracle.jsonl.gz` 160 reads (70 local, 26 `--no-ungapped`, `--rdg/--rfg 100,50` so every seed hit is tried ungapped: 58 successes, 81 failures, 2 local deferrals to the DP), `bowtie2_pairs_ee_oracle.jsonl.gz` 130 pairs whose anchor mate has 11-20 exact copies beyond `-X` (the ee soft limit fires in 115 pair searches), `bowtie2_pairs_local_oracle.jsonl.gz` 130 `--local` pairs with adapters (105 concordant, 8 discordant, 17 unpaired; 110 with soft-clipped mates; 249 mate alignments re-scored column by column from their CIGARs: 0 inconsistent). Regression: the frozen end-to-end sets `bowtie2_heuristic_oracle.jsonl.gz` (220) and `bowtie2_ties_oracle.jsonl.gz` (150) regenerate byte-identical with the extended oracle; `bowtie2_onemm_oracle.jsonl.gz` (140) changes in 1 read (the ungapped path draws no RNG) and `bowtie2_pairs_oracle.jsonl.gz` (180) in 2 pairs (entry tightening, F667). `mapq_local` agrees with the 8200 rows of `bowtie2_local_mapq_oracle.jsonl.gz` (generated from the unique.h text). Sanity (`chk.py`-style recomputation of the CIGAR score column by column, ma 2 / mp 6 / np 1 / gaps 5+3n): 0 inconsistent results over all local files.

(F666) Paired-end `--local`: `extendSeedsPaired` is mode-independent apart from the scores: the mate DP is the local DP of F660 on the `frameFindMateAnchorLeft/RightRect` rectangle (the core-diagonal range is `[maxgap, width - maxgap - 1]`), `peClassifyPair` gets the aligned extents (`refExtent`, soft-clipped bases excluded), `setFragmentLength` uses `getExtendedCoords` (soft-trimmed bases included unless `--soft-clipped-unmapped-tlen`), `AlnSetSumm` / `BowtieMapq2` sum `perfectScore` and `scoreMin.f` over both mates (`s.paired()`) and use the local table, and the tighten blocks use `bestPairScore = perfect1 + perfect2` and `operfectScore`. (F667) The start of `extendSeedsPaired` raises the anchor's `minsc` to `tightened pair score - operfectScore` whenever a second-best concordant pair is known (R4-WP10 applied the tightening only after the first anchor alignment of a call; 2/180 frozen pairs change). Oracle: `genpairs_local` -> `bowtie2_pairs_local_oracle.jsonl.gz` 130 pairs (105 concordant, 8 discordant, 17 unpaired, 110 with soft-clipped mates).

(F668) Options and MCP: `Bowtie2SearchOptions.SeedLength` / `IntervalCoefficient` are nullable (null = the preset of the placement mode: `-L 22 -i S,1,1.15` end-to-end, `-L 20 -i S,1,0.75` local; explicit values win), new `Ungapped` (default true) and `MaxUngapped` (300); `ReadPlacementOptions.Validate` accepts `Mode = Local` with `Heuristic` (only the ungapped placement is refused); MCP `align_read` (`placementMode: local` with `heuristic`, `seedLength` nullable, `seedIntervalCoefficient`) and `align_read_pair` (`placementMode`, `seedLength` nullable, `seedIntervalCoefficient`). (F669) The remainder below.

**Remaining (exact):** (1) the checkpointed backtrace (`rdlen >= cperMinlen` = 2000, `BtBranchTracer` of `aligner_bt.cpp`, `alignGatherEE8/16`, `alignGatherLoc8/16` with the checkpointer's mini-fills, 1780 + about 4000 source lines) is not transcribed; reads of 2000+ bases use the same single-path model as shorter reads; (2) reference non-ACGT characters (`--ignore-quals` and the `--n-ceil` forms: R7-WP3, F724-F726 below) in the suffix array; (3) one mate failing the N / score filter makes `AlignReadPair` return null (Bowtie 2 aligns the other mate unpaired); (4) the `Heuristic` default flip stays undone (needs the real binary: container hand-off `bowtie2-cmp`).

## R7-WP3 (2026-12-05): Bowtie 2 `--n-ceil` forms and `--ignore-quals` (F724-F726)

Sources opened (raw.githubusercontent.com BenLangmead/bowtie2 master, neutral User-Agent, read as text, nothing built or run): `simple_func.h` / `simple_func.cpp` (`f<T>`: `max(I, min(X, C + L·g(x)))`, `parseType`, `parse`), `aligner_seed_policy.cpp` (`PARSE_FUNC`, `NCEIL=`, `nCeil.init(LINEAR, 0.0f, DMAX, DEFAULT_N_CEIL_CONST, DEFAULT_N_CEIL_LINEAR)`, `penMmcType = ignoreQuals ? CONSTANT : QUAL`, `MMP=Q` override), `bt2_search.cpp` (`ARG_N_CEIL`, `ARG_IGNORE_QUALS`, `nceil[mate] = min(nCeil.f<int>(rdlen), rdlen)`, static `nCeil.init(LINEAR, 0, DMAX, 2.0, 0.1)` overwritten by `parseString`, `msinkwrap.nextRead(..., sc.qualitiesMatter())`), `scoring.h` (`initPens`: COST_MODEL_CONSTANT = `consMax`, DEFAULT_N_CEIL_*, `qualsMatter_`).

**F724** `--n-ceil` forms: `BowtieFunction.ParseNCeil` / `NCeilValue`, `ReadPlacementOptions.NCeil` and `NCeilFor` (replaces the five `(int)Math.Min(NCeilFraction · L, L)` sites and the exhaustive model's `(int)(NCeilFraction · length)`). Finding: an explicit `--n-ceil L,0,0.15` is the double 0.15 while the default is the float 0.15f widened (equal truncated values for L ≤ 100 on the oracle set). **F725** `--ignore-quals`: `ReadPlacementOptions.IgnoreQualities` (constant penalty = `--mp` maximum in the exhaustive, heuristic and paired searches); `qualitiesMatter()` only feeds `AlnSinkWrap::nextRead`'s `sameRead` comparison of consecutive reads (result reuse), not modelled (reads are aligned one by one). **F726** oracle default of `n_ceil` corrected (stale 2.0 / 0.1 from the `bt2_search.cpp` static, the real default 0 / 0.15 of `parseString`); frozen cases regenerate byte-identical (`gen 220` cmp). Oracle `gen_nceil` 150 cases (16 forms, 60 ignore-quals, 44 aligned): C# equal on position, end, strand, CIGAR, score, second best, MAPQ. MCP `align_read` `nCeil`, `ignoreQuals`.


## R8-WP2 (2026-12-09): pair with one filtered mate, `sameRead` (F740-F742)

Sources opened (raw.githubusercontent.com BenLangmead/bowtie2 v2.5.4, neutral User-Agent, read as text, nothing built or run): `bt2_search.cpp` (`multiseedSearchWorker` paired branch lines 3239-4060: `nFilterPair`, `scoreFilter`, `filt[]`, `pairPostFilt`, `rnd.init(read_a.seed ^ read_b.seed)` / `read_a.seed`, `interval`, `streak`, `nrounds`, `done[] = {!filt[0], !filt[1]}`, exact / 1-mismatch / seed rounds, `sd.extendSeedsPaired(... !filt[mate ^ 1] ...)`, `EXTEND_POLICY_FULFILLED` handling), `aligner_sw_driver.cpp` (`extendSeedsPaired`: `oppFilt`, `foundMate = !oppFilt`, `swMateImmediately`, the unpaired-anchor branches, `break` after tightening), `aln_sink.cpp` / `aln_sink.h` (`ReportingState`: `nextRead`, `foundConcordant`, `foundUnpaired`, `areDone`, `doneWithMate`, `updateDone`; `AlnSinkWrap::report` returns `st_.done()`; `sameRead`, `nextRead`), `read.h` (`Read::same`).

**F740 DEFECT:** `AlignReadPair` returned null as soon as one mate failed the N / score filter (a documented gap). Bowtie 2 sets `done[mate] = true` for that mate, searches the other with the single-read parameters (no 1.2 interval boost, no `-D` / `-R` halving, RNG seed `read_a.seed`), runs `extendSeedsPaired` with `oppFilt` (no mate rescue, anchor reported unpaired) and reports the pair as unpaired. Implemented (`HeuristicPair.Filt`, `AnchorOnly`, `IntervalFor(..., boost)`), end-to-end and `--local`. **F741 DEFECT (found while porting):** the pair sink treated `count > -M` as done; `AlnSinkWrap::report` returns `ReportingState::done()` (all stages) and `doneWithMate` decides which mate stops (`ApplyPolicy`), the anchor-only branches check `doneUnpaired`, a tightening `break` skips the done checks: `ReportingState` ported; the frozen pair oracles (180 + 130 + 130) regenerate byte-identical, i.e. the change shows only beyond -M alignments. Oracle `bowtie2_heuristic_oracle.py genpairs_filt` 140 pairs (96 end-to-end: N > nCeil, N == nCeil control, one-base mate, both-pass control, all-N mate; 44 `--local` mates of 6-11 bases; 2-6 repeat copies of the anchor): 104 unpaired (58 mate 1 only, 46 mate 2 only), 25 unaligned, 11 concordant; C# equal on position, end, strand, CIGAR, score, XS, MAPQ.

**F742 FINDING (no behaviour to port):** `AlnSinkWrap::sameRead` / `Read::same` are defined but never called; `AlnSinkWrap::nextRead` ends with `return 0` and the two callers in `bt2_search.cpp` (lines 3241 and 4336) ignore the value, so bowtie2 never reuses the result of the previous read, with or without `--ignore-quals` (the R7-WP3 note that `qualitiesMatter()` "feeds result reuse" described the dead code). Oracle `bowtie2_samread_oracle.py` (130 read pairs x 2 policies: `Read::same` transcription, stage 0 always) and a statefulness test over 130 reads.

**Not done (exact):** the checkpointed backtrace for reads of 2000+ bases (`cminlen = 2000`, `cpow2 = 4`: `BtBranchTracer` of `aligner_bt.cpp` 1774 lines with the prioritised branch queue and `best(rnd)`, `alignGatherEE8/16` / `alignGatherLoc8/16` and the checkpointer `Checkpointer` / triangular mini-fills of `aligner_sw.cpp`, `aligner_swsse_*.cpp`): not transcribed; reads of 2000+ bases keep the single-path model; `Heuristic` default flip.


## R9-WP2 (2026-12-15): checkpointed backtrace for reads of 2000+ bases (F770-F779)

Sources opened (raw.githubusercontent.com BenLangmead/bowtie2 v2.5.4, neutral User-Agent, read as text, nothing built or run): `aligner_bt.cpp` (1774 lines, all of it: `triangleFill`, `squareFill`, `BtBranch::init`, `examineBranch`, `addOffshoots`, `flushUnsorted`, `trySolutions`, `trySolution`, `nextAlignmentBacktrace`, `nextAlignmentFill`, `nextAlignment`), `aligner_bt.h` (`BtBranchProblem::initBt`, `BtBranch`, `BtBranchTracer::initBt`/`best`/`size`, `leftmostCol`/`uppermostRow`), `aligner_sw.cpp` (`initRef`, `align` lines 495-740, `nextAlignment` 740-1145), `aligner_sw.h` (`backtrace`, members), `aligner_swsse_ee_u8.cpp` (`alignGatherEE8`, `gatherCellsNucleotidesEnd2EndSseU8`), `aligner_swsse_ee_i16.cpp` (`alignGatherEE16`), `aligner_swsse_loc_u8.cpp` (`alignGatherLoc8`), `aligner_swsse_loc_i16.cpp` (`alignGatherLoc16`), `sse_util.h` (`Checkpointer`, `CpQuad`), `aligner_sw_nuc.h` (`DpBtCandidate`, `NBest`), `bt2_search.cpp` (`cminlen = 2000`, `cpow2 = 4`, `doTri = false`, `--tri`, call sites 3652-4160).

**F770 checkpointed path.** `SequenceAssembler.Bowtie2Checkpoint.cs` (`BowtieCheckpointDp`): `rdlen >= cperMinlen_` selects `alignGatherEE8` (end-to-end, `minsc >= -254`), `alignGatherEE16`, `alignGatherLoc8` (8-bit local, saturation `score + bias >= 255` -> 16-bit) and `alignGatherLoc16`; the candidate cell is traced by `BtBranchTracer::initBt` through `squareFill` (default) or `triangleFill` (`--tri`), then `trySolutions(false)` / `trySolution`. Options `CheckpointMinLength` (2000), `CheckpointPow2` (4), `CheckpointTriangles` (false); `NextAlignments` takes `h` and chooses the branch, so single reads and both pair paths (anchor extension, mate window) use it.

**F771 `Checkpointer` conversions and stored cells.** The striped kernel is not re-implemented; H/E/F come from the same recurrences as the non-checkpointed model (oracle: numpy anti-diagonals, checked equal to `fill_dp` / `fill_local` on random cases) and the cells the SSE code commits are read through the same conversions: end-to-end 8-bit byte 0 -> MIN_I16 else byte - 0xff; 16-bit raw != MIN_I16 -> raw - 0x7fff in `int16_t` arithmetic (wraps below -32768, reproduced); local the byte, or raw + 0x8000. `qdiag1s/qdiag2s` (two diagonals per 2^cpow2) for triangles, `qrows` (rows 2^k - 1) and `qcols` (columns 2^k - 1) for squares; `scoreSquare` converts the column words in int64 (no wrap), `scoreTriangle` returns the stored int16.

**F772 tracer, line for line.** `squareFill` / `triangleFill` mask computation with `int16_t` narrowing, the always-true `> MIN_I64` tests (a MIN_I16 diagonal still sets mask bit 1), local clamping of unreachable neighbours to 0 inside `allowGaps` (square) versus only reachable ones (triangle), selection order diagonal > H-up > F-up > H-left > E-left (E state: H-left then E-left; F state: H-up then F-up; `sel == -1` falls into the reference-gap branch), `CHECK_ROW_COL` marking every cell entered (also the zero-score cell a local trace enters before `done`), `sawcell_` kept across all candidates of one DP rectangle, abort = failed attempt. `trySolution`: N ceiling over mismatch edits only (a read N against a reference N is a "match" and is not counted), core diagonal over the bottom cell of every branch, `off = leftmostCol` / `trimBeg = uppermostRow` of the last branch.

**F773 FINDING, the tracer does not use the random source.** `fill == true` is the only value `SwAligner::backtrace` passes (every call: `true, true`), so `best(rnd)`, `addOffshoots`, `examineBranch`, `flushUnsorted` and `nextAlignmentBacktrace` (the prioritised branch queue with `best(rnd)`) are never reached; `triangleFill` / `squareFill` take `rnd` and never use it. The checkpointed path therefore changes later random draws only through the attempt count, like the full-matrix path (`reseed = nextU32() + 1`, `init(reseed + 1)` for 8-bit, `init(reseed)` for 16-bit). The branch queue (~300 lines) is not ported: proof = the call-site grep above.

**F774 FINDING, end-to-end candidates.** `alignGatherEE8/16` add the last-row cells with `score >= minsc` per column (`btdiag_.add(i - rfi_, cand)`, one per column so the N = 2 never drops one) = the same list as `gatherCellsNucleotidesEnd2EndSseU8`; but the `reportedThrough` start skip is disabled when `checkpointed`, and a candidate whose first cell was visited earlier aborts inside the tracer after its RNG draw.

**F775 FINDING, local candidates (`NBest` keeps the two LOWEST).** `alignGatherLoc8/16` collect during the fill, per column whose maximum >= minsc (early stop as in the full model), the cells with `H >= minsc` whose query-profile word is positive (a match; no `row >= ceil(minsc/ma) - 1`, no diagonal-successor rule) into `btdiag_` = `NBest<DpBtCandidate>` with N = 2 per diagonal. `NBest::add` inserts when `o > elts_[i]`; `DpBtCandidate::operator>` is documented "sorts later" and returns true for a LOWER score, so each diagonal keeps its two lowest-scoring candidates. Transcribed as written (nothing compiled): local alignments of 2000+ bp reads start from low-scoring cells of the diagonal and are often truncated / soft-clipped (oracle: a 2179 base read aligned with score 148 although a 2670-point path exists). The 16-bit gather also differs in `score == MIN_I64` when a column maximum is raw MIN_I16 (a zero column).

**F776 local early stop and flags.** 8-bit local returns at the first column with `score + bias >= 255` (flag -2, 16-bit gather redone), the bail test `score < minsc && max(score,0) + ncolleft * ma < minsc` is applied after the saturation test, and a column is gathered in the next iteration only when its score >= minsc (the last column after the loop unless bailed).

**F777 pairs.** The anchor extension and the mate-window DP both reach `NextAlignments`, so mates of 2000+ bases take the checkpointed path; oracle pairs below.

**F778 options / MCP.** `align_read`, `align_read_pair`: `checkpointMinLength`, `checkpointPow2`, `checkpointTriangles` (additive); `Bowtie2SearchOptions.Validate` rejects `CheckpointMinLength < 1` and `CheckpointPow2` outside [1, 16] (`per >= 2` is asserted by `squareFill`). `Heuristic` default NOT flipped.

**F779 equivalence check.** With `cminlen` lowered to 30 the oracle's checkpointed path and its full-matrix path return the identical alignment on 30/30 end-to-end reads of 60-100 bases for both square and triangular fills (cpow2 2..4): the tracer reproduces the single-path backtrace except where the tie rules differ; local differs as F775 explains (25/30).

**Oracle counts (frozen):** `bowtie2_heuristic_oracle.py gen_ckpt` 130 end-to-end reads (125 aligned, 110 gapped, 20 with N), `gen_ckpt_local` 130 local (126 aligned, 124 soft-clipped, 126 gapped, 18 with N), `gen_ckpt_tri` 36 (`--tri`; 32 aligned, 31 gapped), `gen_ckpt_tri --local` 30 (28 aligned, 27 soft-clipped), `genpairs_ckpt` 36 pairs (all concordant; 2000-2064 base mates, -X 4500), `genpairs_ckpt_local` 36 pairs (28 concordant, 7 discordant, 1 unpaired); reads 2000-2179 bases, 2-35 mismatches, 0-4 insertions and deletions, Ns, junk flanks (local). C# equals the oracle on every field (position, end, strand, CIGAR, score, second best, MAPQ; pairs: kind, both mates, MAPQ, TLEN).

**Not done (exact):** the striped SSE kernel itself (cells come from the full matrices; the 16-bit local score above 32767 is not wrapped), the `fill == false` branch queue (unreachable, F773), the debug-only `cpdebug` cells, the `Heuristic` default flip (needs the real binary).


## R10-WP7 (2026-12-15): real bowtie2 2.5.2 binary (F860-F864)

Installed with `apt-get install bowtie2` (bowtie2 2.5.2-1, `bowtie2-align-s version 2.5.2`; the port is 2.5.4, changed code between 2.5.2 and 2.5.4 not diffed). Oracle `tools/review/oracles/B10/bowtie2_real_oracle.py` (frozen `bowtie2_real_oracle.jsonl.gz`, 4 sets, 1,130 rows, both modes), `bowtie2_real_vs_frozen.py` (real binary vs every row of the existing transcription corpora), `bowtie2_real_cmp.py`. FASTA reads (every quality 'I'), `--seed 0`, the C# side is `AlignRead` with the heuristic search and the read name.

**F860 (defect, fixed).** Real bowtie2 reports gap runs LEFT-NORMALISED: a deletion / insertion is moved left through aligned columns that are matches on both sides of the swap (read base = reference base before the gap = the base the gap gives up), one aligned column stays in front; the `--gbar` barrier only restricts where the DP opens a gap, the reported run may end up inside it (`--gbar 6` still gives `5M1I23M`). Repro: read `TAAAATTCAACGGCGAATGCACGTAGCGT` on a 68-base reference, real `5M1I23M` (also with `--gbar 6`), C# `6M1I22M`. Set C (384 rows: gaps of 1-4 bases at read offsets 0-15, both modes, both strands): C# equalled all real fields on 376/384 rows before, 384/384 after; 300/300 gapped end-to-end reads of the exploratory corpus (rule fitted on 283/300, then 300/300). The source locus in Bowtie 2 was not identified (behaviour inferred from the binary); `NormalizeGapsLeft` is applied to the reported hit in the heuristic and exhaustive placements and to both mates of `AlignReadPair`. Re-baselined by the binary: `bowtie2_ties_oracle.jsonl.gz` row `tie2_25` (`5M1D25M` -> `4M1D26M`, real: `4M1D26M`), `bowtie2_local_oracle.jsonl.gz` row `loc7_61` (`3S5M1D24M8S` -> `3S4M1D25M8S`, real: `3S4M1D25M8S`) and 15 placement cigars (1 depth vector) of `gapped_cover_oracle.jsonl.gz` (the independent DP oracle `gapped_cover_oracle.py` now accepts a left-normalised CIGAR when an un-normalised path in its shift chain is barrier-clean; the 5 of those 15 reads the real binary aligns all equal the new CIGAR, the other 10 are reads the real heuristic leaves unaligned).

**F861 (transcription vs binary).** Every frozen row of the existing Python transcription corpora run through the real binary (POS, CIGAR, AS, XS, MAPQ, strand): `bowtie2_ties_oracle` 149/150 (the F860 row), `onemm` 136/140, `heuristic` 217/220, `local` 217/220, `local_ties` 150/150, `local_onemm` 133/140, `local_sat` 125/130, `ungapped` 159/160, `nceil` 148/150: 1,434 of 1,460 rows identical (98.2 %). The 26 differing rows are the F860 row and tie placements among equal-scoring repeat copies (F862) and their XS / MAPQ.

**F862 (open, DOABLE).** Tie placement of 1-mismatch hits: a 60-base read with one mismatch at offset p on a reference with two identical 60-base copies. Real picks copy 1 / copy 2 about 50 / 50; the C# pick equals the real pick on 150/150 reads for the exact read and for p = 30 (end-to-end) but on only 40-60 % of the reads for p in {3, 8, 15, 25, 35, 45, 52, 57} (local: 12-25 of 40 for every p), set D of `bowtie2_real_oracle.jsonl.gz` (240 rows, 95 differ in the reported copy, `agrees` flags). The up-front 1-mismatch range, the rows' order (forward vs mirror index tested with a mirror suffix array: no change) and the exact path are not the cause; the number of random draws before the tie shuffle is the candidate. Not resolved without the sources of `aligner_seed.cpp` / `sam.cpp` reporting; the divergent rows keep score, strand, CIGAR and MAPQ and differ in which copy is reported (`OpenRows_DifferOnlyInTiePlacement`). Rows with `agrees = false` in set B (1 end-to-end, 7 local) are the same effect (set B: 3 copies of a 600-base repeat).

**F863 (F775 confirmed).** Real bowtie2 `--local` truncates 2000+ base reads exactly as the checkpointed port predicted: 2000 / 2200 / 2500 / 3000-base reads with 1 % substitutions give `822M475I1M702S` (AS 136), `501M276I1M1422S` (139), `475M258I1M1766S` (149), `290M133D1M2709S` (146) (a full-length alignment of 2000+ bases would score 3800+); reads below 2000 bases align full length. `AlignRead` with the heuristic search reproduces all 26 set-A rows (13 reads x 2 modes) exactly (POS, CIGAR, AS, XS, MAPQ, strand) - the F775 reading of `NBest::add` / `operator>` is real Bowtie 2 behaviour (a defect of Bowtie 2 itself, kept).

**F864 (Heuristic default, owner decision).** On 346 reads <= 400 bases of sets A-C (both modes): the exhaustive default aligns 23 of 52 (end-to-end) and 13 of 22 (local) reads that real bowtie2 leaves unaligned, and equals the real alignment SCORE on all 294 + 324 reads that real bowtie2 aligns (positions equal on 284 / 294 and 314 / 324, MAPQ 291 / 294); the heuristic search leaves the same reads unaligned (0 alignability differences on 1,130 rows) and equals every field on 99.1 % of the 890 rows of sets A-C. Evidence only; the default is not flipped.

**Packages installed for WP7-WP11 (user-approved distro packages, apt only):** bowtie2 2.5.2-1, hmmer 3.4+dfsg-2, spades 3.15.5+dfsg-7, velvet 1.2.10+dfsg1-8, idba 1.1.3-8, sga 0.10.15-7build1, trf 4.09.1-6, bwa 0.7.17-7, mummer 3.23+dfsg-8, samtools 1.19.2-1build2, jellyfish 2.3.1-3build1 (plus their dependencies, e.g. abyss 2.3.7-2ubuntu3). Not packaged / not installed: miniprot, Musket (stay BLOCKED: building downloaded source is outside the approval).

### R10-WP18 (F970-F989, 2026-12-16): F862 closed (seed-hit skip of `prioritizeSATups`), independent real-binary repeat corpus

**Sources opened** (raw.githubusercontent.com, neutral User-Agent, read as text only, nothing built from them): `BenLangmead/bowtie2` v2.5.2 `aligner_sw_driver.cpp` (`eeSaTups`, `prioritizeSATups` lines 495-760, `extendSeeds`), `aligner_seed.h` (`sort1mmEe`), `aln_sink.cpp` (`selectByScore`, the tie shuffle), `random_util.h` (`Random1toN`), `bt2_search.cpp` (`multiseedSearchWorker`: `rnd.init(read_a.seed)` at 3329, the 1-mismatch / exact up-front blocks, `ROTL(sd, 20)` only in `multiseedSearchWorker_2p5`).

**F862 (defect, fixed).** Hypotheses tested and rejected with the real binary: an offset in the number of draws before the final tie shuffle (0..39 extra `nextU32` draws before the shuffle x 0..39 before the seed rounds scored at most 60 % on the 200 one-mismatch rows of set D, i.e. chance), a re-initialised stream at `finishRead` (only the `_2p5` worker does that). Real `bowtie2 --met-read` per-read counters then showed that `ResResolve` (elements resolved) is 4 for D3/D15/D45/D57 reads while the port resolved 10/8/8/10: `SwDriver::prioritizeSATups` (seedmms = 0, the value passed by the seed rounds of `extendSeeds`) **skips a seed hit that lies inside the extended boundaries (`seedExRangeFw_/Rc_`: 5' offset - nlex|nrex, seed length + nlex + nrex, range size) of a hit processed earlier in rank order on the same strand when its range is not larger** (`nrange--`, `nelt -= sz`); the port had no skip (its oracle comment said "seedmms = -1: no covered-range skipping", which is the value of the *end-to-end* calls only). The skipped hits change the number of rows resolved and therefore the random stream before the shuffle of the two equal-score copies. Fix: `ExtendSeeds` keeps `HeuristicRead.ExRangeFw/ExRangeRc` (per read = per mate, kept across the -R rounds, as `nextRead` clears them once per read) and drops covered hits in rank order before the sort.
Numbers: set D one-mismatch rows (2 x 100) differing from real bowtie2 2.5.2: 95 -> 0; all 1,130 frozen real rows (sets A-D, end-to-end + local) equal in POS / CIGAR / AS / XS / MAPQ / strand (before: 26 differing); per-read resolved elements equal the real `ResResolve` for D3/D15/D30/D45/D57 (4/4/6/4/4).
**Independent corpus** (`bowtie2_real_repeats_oracle.py`, seeds fixed before the fix was written): 12-kb reference with repeat families of 2, 3, 5 and 9 copies (unit 150/90/60/40 bases, copies 0-3 % diverged), 500 reads x end-to-end/local = 1,000 rows with 0-3 substitutions, both strands: **1,000/1,000 equal**; 74 rows have an equal-score second copy (XS = AS) in the real output. The corpus was not used while developing the fix other than for this final check.
**Python transcription oracle** (`bowtie2_heuristic_oracle.py`): `extend_seeds` now applies the same skip (`ex_range_fw/rc` per read state); the frozen transcription corpora were re-generated and only the rows whose result changed were replaced (rows hand-baselined to the real binary in F860, `tie2_25` and `loc7_61`, kept): heuristic 3, pairs 4, onemm 4, nceil 1, local 2, local_onemm 8, local_sat 8, ungapped 3, pairs_local 5, pairs_filtered 19 rows; ties, local_ties, pairs_ee unchanged; the 2000+ base checkpoint corpora were replayed row by row through the updated transcription: `bowtie2_ckpt_local_oracle` 15 of 130 rows changed (ckl3_12, 4_17, 5_21, 5_22, 6_26, 7_28-31, 10_42, 11_44, 11_46, 12_50, 14_58, 26_104), `bowtie2_ckpt_oracle`, `_tri`, `_tri_local`, `_pairs`, `_pairs_local` unchanged.

**F980-F989 numbering used by this WP:** F970 IDBA trailing odd read, F971 IDBA `(int)NaN`, F972 SGA vertex order, F973 Bowtie 2 16-bit local wrap, F980 = F862, F981 independent repeat corpus, F982 HMMER callers, F983 HMMER residual, F984 nucmer index-0 option.

**F973 (Bowtie 2 local scores above 32767 - BLOCKED by resources, proof).** Real `bowtie2 --local` on exact 16,000-25,000-base reads gives AS = 2 x length (no wrap) because exact reads are scored by the end-to-end ungapped path, not the SSE kernel; a 17,000-base read with one substitution is also scored ungapped (1-mismatch end-to-end hit: `17000M AS:i:33992`). Reads that need the DP kernel (>= 2 differences) abort under a 4 GB address-space limit (`Out of memory allocating 134217729 SSERegI's for DP matrix`, 16,000-base read) and the unrestricted run was killed by the shared 16 GB memory limit; no oracle value can be produced on this machine, and the port's DP for such reads needs the same matrix. The 16-bit wrap stays documented, not reproduced.

## R16-WP4 (2026-12-16): real bowtie2 2.5.2, round 2 - FASTQ qualities, option matrix, presets, paired-end (F1350-F1359)

Oracle: distro `bowtie2` 2.5.2 (apt `bowtie2 2.5.2-1`, user-approved), `-p 1`, default `--seed 0`. Generator `tools/review/oracles/B10/bowtie2_real_round2_oracle.py` (frozen `bowtie2_real_round2_oracle.jsonl.gz`, 7,212 rows + 3 reference records: 5,100 single-end FASTQ rows on two references with a 3-copy repeat, reads of 40-120 bases with 0-6 substitutions, 0-2 indels, 0-2 N, random / low / descending / `#` quality strings, 52 option sets, end-to-end and local; 2,112 pairs = 96 pairs x 22 option sets on a 9-kb reference, 12 geometries: fr, swapped, ff, rf-like, overlap, containment, dovetail, too far, short fragment, unalignable mate). Sources opened (reading only, nothing compiled or run): `bt2_search.cpp` (`ARG_N_CEIL`, the paired `multiseedSearchWorker` seed rounds), `aligner_seed_policy.cpp` (`PARSE_FUNC`), `simple_func.h`, `presets.cpp`, `aligner_sw_driver.cpp` (`extendSeedsPaired`), `aln_sink.cpp` (`finishRead`), `sam.cpp` (`XS:i`), `NEWS` (2.5.3 / 2.5.4 / 2.5.5).

**Result before the fixes** (same corpus, harness = the test): single-end 8 of 4,560 rows differ (all `--n-ceil C,1`), pairs 226 of 2,112 (16 root causes below); **after: 5,100 / 5,100 and 2,112 / 2,112 rows equal in POS, CIGAR, AS, XS, MAPQ, strand and (pairs) FLAG, TLEN, pair type**. The 8 presets, `-L`, `-i` (S / C / L / G), `-D`, `-R`, `--mp`, `--ignore-quals`, `--np`, `--n-ceil`, `--rdg`, `--rfg`, `--gbar`, `--score-min`, `--ma`, `--trim5/3`, `--phred64`, `--seed`, `--norc`, `--nofw` and the pair options needed no other change.

**F1350 (defect, fixed) `--n-ceil` parsing.** `bt2_search.cpp:1499-1507` appends `L,` to every one- or two-token argument (`polstr += ("L," + args[0])`), and `PARSE_FUNC` reads a non-numeric token as 0 (`istringstream >> double`). `C,1` is therefore the linear function 0 + 1 x length, not the constant 1. The port prepended `L` only when the first token did not start with a letter (R7-WP3, F724) and the Python transcription did the same, so both agreed with each other and not with the binary. Repro: a 120-base read with two N columns, `--n-ceil C,1`: real aligns it (AS -12, MAPQ 42), the port returned unaligned (8 of 90 reads of the corpus). Fix: `BowtieFunction.ParseNCeil` (+ `ReadStreamDouble`), Python `parse_nceil` / `stream_double`; the R7-WP3 expectations `C,5 -> C,5,0.15`, `G,2 -> G,2,0.15` were wrong (now `L,0,5`, `L,0,2`), `bowtie2_nceil_oracle` 1 row re-frozen.

**F1351 (defect, fixed) mate-strand flag of unpaired mates.** When both mates of a pair are reported as unpaired alignments (`YT:Z:UP`, `--no-discordant` or non-unique mates) the real binary sets 0x20 from the other mate's strand (flags 97 / 145 / 81 / 161); the port wrote 65 / 145 / 81 / 129. 77 real UP pairs with both mates aligned; fixed in `FinishPair`.

**F1352 (defect, fixed) no `XS:i` for a mate of a UP pair.** `sam.cpp` prints `summ.bestUnchosenPScore(mate)` for a mate that is part of a pair, which is invalid when the pair is not concordant / discordant: 0 of 601 real UP mates carry `XS:i`, although the MAPQ still uses the unpaired second-best score. `MateAlignment.XsReported` / `XsScore` added (`SecondBestScore` keeps the MAPQ input, so the transcription-oracle tests are unchanged); the MCP DTO prints `XsScore`.

**F1353 (defect, fixed) seed-round `break` of the paired search.** In the round loop of `multiseedSearchWorker` both "no seeds instantiated" and "no seed alignments" run `done[mate] = true; break;` (`bt2_search.cpp` ~3838-3856), which leaves the loop over the mates: when the mate listed first has no seed hit the second mate gets no seeds in that round. A pair uses `ceil(R/2)` = 1 round with the default `-R 2`, so a mate 2 whose mate 1 does not align (junk, many differences, short) is missed by the real binary although it aligns alone; `-R 4` (2 rounds) or a denser `-i` reaches it. The port (and its Python transcription) used `continue`. 9 default pairs of the corpus (P2, P3, P8, P31, P38, P59, P70, P80, P83: the real result is both mates unaligned, the port reported 6-100 base mate alignments) and 150 further rows over the option sets; 6 of the 11 corpus pairs whose mate 1 does not align alone but whose mate 2 does lose mate 2 in the real paired run (the other 5 are reached by the exact end-to-end / 1-mismatch passes or a live first mate), and 3 more pairs lose both mates (mate 1 aligns alone only through its second seed round, which a pair does not run). Transcription corpora re-frozen: `bowtie2_pairs_oracle` 8 rows (7 UP and 1 CP now unaligned), `bowtie2_pairs_local_oracle` 6 rows.

**F1354 (feature, done).** `Bowtie2SearchOptions.Preset(name, local)` = `presets.cpp` (`--very-fast` ... `--very-sensitive-local`; `--very-fast` with `--local` is `very-fast-local`), `IntervalFunction` / `ParseInterval` = `-i` as a `SimpleFunc` (C / L / S / G, missing tokens keep the preset's constant / coefficient), `NoForward` = `--nofw`; MCP `align_read` / `align_read_pair` `preset`, `seedInterval`, `noForward`, pair `ignoreQuals`, `maxMismatchPenalty`, `minMismatchPenalty`, `nPenalty`, `nCeil`; `failStreak` / `reseeds` became nullable (null = the preset's value, so the schema default is unchanged).

**F1355 (A23-12, done) Python transcription oracle.** `bowtie2_heuristic_oracle.py` gained `norm_gaps_left` (port of `NormalizeGapsLeft`, applied to the reported single read and to both mates / the unpaired mates of a pair), so the two rows hand-baselined in F860 (`tie2_25`, `loc7_61`) are produced by the generator. Full regeneration with the default seeds and sizes reproduces **all 19 transcription corpora byte for byte** (heuristic 220, pairs 180, ties 150, onemm 140, nceil 150, local 220, local_ties 150, local_onemm 140, local_sat 130, ungapped 160, pairs_ee 130, pairs_local 130, pairs_filtered 140, ckpt 130, ckpt_local 130, ckpt_tri 36, ckpt_tri_local 30, ckpt_pairs 36, ckpt_pairs_local 36). Two reproducibility holes of the CLI were closed: `gen_ckpt_tri_local` did not exist (the committed rows came from an unrecorded command; seeds recovered by matching the first reference: 20261402 local, 20261403 tri, 20261405 pairs_local, 20261406 tri_local) and the other seeds were not defaults. `regen_bowtie2_corpora.py` regenerates and compares every corpus (and the real round-2 corpus).

**F1356 (finding, open, DOABLE) `-k N` / `-a`.** Probe (`-k 1`, `-k 3`, `-a`, `--local -k 3`, 90 reads each, first non-secondary line of the real output vs the port's primary): 50, 48, 48, 60 of 90 rows differ (MAPQ 255 in `-k` mode, different search stop: `khits > 1` raises the streak limits, `-M` tightening is off, selection among the found alignments). The port has no multi-report API: an `AlignReadAll` returning the reported alignments with FLAG 256 and the `-k` / `-a` stop rules is needed (`AlnSinkWrap::finishRead` `selectByScore` with `khits`, `ReportingParams`).
**F1357 (finding, open, DOABLE) `-N 1`.** 17 of 90 end-to-end and 16 of 90 local reads differ: the seed search allows a mismatch in the seed (`SeedAligner` with `Seed::mmSeeds(1, ...)` zone constraints); the port implements `-N 0` only.
**F1358 (finding, measured).** `--no-1mm-upfront`, `--no-exact-upfront` and `--local --no-1mm-upfront` give 0 differences on 90 reads each (the up-front passes only reorder equal results on this corpus); the port always runs both passes, the flags are not exposed.
**F1359 (release-note check).** Diff of the 2.5.2 sources against 2.5.4 and 2.5.5 (raw files from the project repository, reading only) for `aligner_sw_driver.cpp aligner_sw.cpp aligner_seed.cpp aligner_bt.cpp aln_sink.cpp aln_sink.h bt2_search.cpp sam.cpp pe.cpp scoring.h unique.h simple_func.h presets.cpp pat.cpp random_source.h dp_framer.cpp aligner_result.cpp aligner_seed_policy.cpp random_util.cpp aligner_swsse_ee_u8.cpp`: **2.5.3 / 2.5.4** change `aln_sink.cpp` only in the summary counters `nconcord_uni1/2` (the 2.5.0 over-count revert), `bt2_search.cpp` only for `--sam-opt-config` and `-f` / `-F` handling, `pat.cpp` (empty FASTQ records, comments) - no change to seed search, DP, pairing, MAPQ or the reported fields; **2.5.5** adds `-d` (deterministic `-k` / `-a`, `aligner_sw_driver.cpp` 325 lines) and a low-quality-seed cut `ncut_f` in `aligner_seed.cpp` (only with the new option) plus runtime AVX selection. The 2.5.2 oracle therefore is valid for the 2.5.4 behaviour modelled here; `-d` belongs to F1356.

**`Heuristic` default flip (WP17, evidence only).** Nothing in this round contradicts the F864 evidence: the heuristic search equals the real binary on 7,212 rows (5,100 single-end + 2,112 pairs, FASTQ qualities, 52 + 22 option sets) while the exhaustive default has no pair model at all and no seed-round behaviour (F1353), no `-L/-i/-D/-R` and no presets. For the flip the remaining gaps are `-k/-a` (F1356) and `-N 1` (F1357).


## R19b (2026-12-21): Bowtie 2 `-k` / `-a`, `-N 1`, `--dpad`, `--gbar`, `--no-exact-upfront` / `--no-1mm-upfront` against the real binary (F1356-F1359, F1600-F1604)

Oracle: distro `bowtie2` 2.5.2 (apt `bowtie2 2.5.2-1`), `-p 1 --reorder --show-rand-seed`. Generator `tools/review/oracles/B10/bowtie2_real_r19b_oracle.py` (frozen `bowtie2_real_r19b_oracle.jsonl.gz`, loaded through `OracleData`): 4 references with diverged repeat families / tandem arrays / a unique reference for the gapped reads, FASTQ reads with random quality strings, N-rich and gapped reads. **17,000 single-end rows** (every SAM record of every read: FLAG, POS, MAPQ, CIGAR, AS, XS, XN, XM, XO, XG, NM, MD, ZS, YT; 19,196 records, 2,852 reads unaligned, 2,275 reads with more than one record) and **768 pairs**:

| feature | rows | option sets | equal to the real binary |
|---|---|---|---|
| `-k N` / `-a` (end-to-end, `--local`, with `-N 1`, presets, `--nofw/--norc`, `--score-min`, `--ignore-quals`, `--mp`, `--rdg/--rfg`, `-L`, `-D/-R`) | 8,100 | 27 | 8,100 |
| `-N 1` (`-L`, `-i`, `-D/-R`, presets, `--ignore-quals`, `--nofw/--norc`, `--seed`, `--local`, `--ma`) | 4,490 | 19 | 4,490 |
| `--dpad 0/1/2/3/5/8/30` (+ `--rdg`), `--local --dpad` | 1,320 | 12 | 1,320 |
| `--gbar 1/2/5/10/20`, `--local --gbar` | 880 | 8 | 880 |
| `--no-exact-upfront`, `--no-1mm-upfront`, both, `--local` | 1,110 | 6 | 1,110 |
| round-2 axes re-run with the full record (`-L`, `-i`, `--ignore-quals`, `--nofw`, `--norc`, `--local`) | 1,100 | 10 | 1,100 |
| pairs: `-N 1`, `--local -N 1`, up-front flags, `--dpad`, `--gbar` | 768 | 8 | 768 |

First run on a 9,352-row corpus: 3 rows differed (2 x F1600, 1 x the F1358 mirror-index effect); after those fixes the corpus was extended to 17,000 rows (two more references, tandem arrays, N-rich reads) and 1 more row differed (F1601); after the fixes **17,000 / 17,000 single-end rows and 768 / 768 pairs equal**.

**Sources opened (reading only, nothing compiled or run):** bowtie2 v2.5.2 `bt2_search.cpp` (`-k`/`-a`/`-M` parsing 1195-1280, `ReportingParams` 3040, `streak/mxIter/mxDp/mxUg` scaling 3342-3364, `multiseedSearchWorker` rounds, `Seed::mmSeeds(multiseedMms ...)`, the `multiseedMms > 0 || do1mmUpFront` index load 4718), `aln_sink.cpp` (`ReportingState::foundUnpaired/areDone/getReport/finish`, `AlnSinkWrap::finishRead` unpaired branch, `selectByScore`), `aln_sink.h` (`reportHits`: primary flag, one record per selected alignment), `unique.h` (`BowtieMapq2`: 255 for a non-primary or an un-maxable read without a second best), `sam.cpp` (`printAlignedOptFlags`: `XS:i` = `bestUnchosenUScore`, `ZS:i` only with `--show-rand-seed`, no `NH`), `aligner_seed.cpp` (`Seed::instantiate`, `oneMmSeeds`, `searchSeedBi` mismatch recursion, `reportHit`), `aligner_seed.h` (`Constraint` `mmsCeil`, `SeedResults::add/rankSeedHits(all)`), `aligner_sw_driver.cpp` (`extendSeeds`, `prioritizeSATups` `seedmms == 0` guards, `eeSaTups`, `extend`), `aligner_sw.cpp` (`nextAlignment`), `aligner_swsse_ee_u8.cpp` (`gatherCellsNucleotidesEnd2EndSseU8`, core-diagonal rejection), `random_util.h`.

**F1356 (done) `-k N` / `-a`.** `Bowtie2SearchOptions.ReportLimit` (`-k`) / `ReportAll` (`-a`); `SequenceAssembler.AlignReadMulti` returns every record. Rules (all verified on 8,100 rows): (1) `-k`/`-a` set `mhits = 0`, so the search is done at the k-th alignment (`areDone`: `cnt >= khits && !mhitsSet`), `msample` is false and `--tighten` raising of the minimum score is off (`msink->Mmode()`); (2) `khits > 1` raises the per-read limits by `(k-1) x 10` (`-D` streak) and `(k-1) x 20` (extend iterations, DPs, ungapped extensions), `-a` removes them; `-a` also gives `Random1toN` `withoutReplacement = true` and makes `rankSeedHits` deterministic (offsets 1..n-1 forward / reverse complement, then 0 forward, 0 reverse complement, no random draw); (3) at the end `selectByScore` sorts all alignments found by (score, index) descending, shuffles the equal-score streaks with the read's random stream, and `getReport` selects the first `min(n, k)`; the first record is primary (flag 0 / 16), the others get flag 256, MAPQ 255 and the same `XS:i` (`bestUnchosenUScore` = the score of the second-ranked alignment of the whole set); (4) a primary record of a read with a single alignment gets MAPQ 255 (`!flags.canMax() && !s.exhausted && !hasSecbest`; `exhaustive[]` is never set true), otherwise `BowtieMapq2`; (5) `XN:i` = 0 here (reference N count of the DP window is not modelled; the corpus references have no N), `ZS:i` = `Bowtie2ReadSeed`; bowtie2 2.5.2 prints no `NH:i` and `YS:i` exists only for paired records. Paired `-k/-a` is not implemented (`AlignReadPair` throws): DOABLE remainder (`ReportingState` concordant lists, `selectByScore` with pairs, `YS:i`, mate rescue per alignment).
**F1357 (done) `-N 1`.** `Bowtie2SearchOptions.SeedMismatches` = 1: `Seed::oneMmSeeds` = left-to-right (first `ceil(L/2)` exact, one mismatch allowed in the rest, exact included) + right-to-left (last `floor(L/2)` exact, exactly one mismatch in the rest, `mmsCeil = 0`); an `N` in the seed is charged to the zone's only mismatch at instantiation (`Constraint::chargeN`; not allowed in an exact zone, a second `N` disqualifies the strategy); all ranges of one seed position / strand form one `QVal` (`HeuristicSeedHit.QSize`) that `rankSeedHits`, `uniquenessFactor` and `averageHitsPerSeed` treat as one entry; `prioritizeSATups` neither skips covered seed hits nor records extended boundaries when `seedmms != 0`. 4,490 + 768 rows equal.
**F1358 (done) `--no-exact-upfront` / `--no-1mm-upfront`.** `ExactUpFront` / `OneMismatchUpFront` skip the two up-front passes; **the flags change the search more than the F1358 probe showed:** with `-N 0 --no-1mm-upfront` the mirror index is not loaded (`if(multiseedMms > 0 || do1mmUpFront)` at `bt2_search.cpp` 4718 / 5020), `ebwtBw == NULL` and `SwDriver::extend` does not extend a seed hit to the right (`lim > 0 && ebwtBw != NULL`), which changes the `RowSampler` weights; one `--local --no-exact-upfront --no-1mm-upfront` read of the corpus differed until `ExtensionLengths(..., rightExtension)` modelled it. 1,110 rows equal.
**F1600 (defect, fixed) `SwDriver::extend` passes an `N` of the read.** `(nonz != rdc && rdc <= 3)` never breaks for `rdc = 4`: the left / right extension of a seed hit goes on through a read `N` as long as every row of the SA range has the same single preceding / following character (the range neither splits nor shrinks). The port stopped at the `N`. Effect: `nlex` / `nrex` (and thus the `RowSampler` weights and the order of extension attempts) differ for N-rich reads. Repro: `-k 4 -N 1`, 75-base read with `NN` and `N` (tandem array): real reports alignments 899 / 936 / 862 / the gapped 827, the port 862 / 973 / 936 / 899 (2 of 8,100 rows before the fix). `ExtensionLengths` / `RefCharToMatch`.
**F1601 (defect, fixed) DP success is `swa.align()`, not "an alignment came out".** `extendSeeds` counts `found = swa.align(bestCell)` (a candidate cell with score >= minsc exists in the last row of the DP rectangle) as a DP success (`nDpFail = 0`) even when every backtrace from the candidates is then rejected (candidate outside the core diagonals, start cell already reported through); the port counted a failure when the first `nextAlignment` returned nothing, so `-D` ended too early. Repro (`--very-fast -N 1`, `-D 5 -R 1`): a 120-base read inside a 27-base tandem array, real finds the shifted alignment (AS -72, XS:i -72, MAPQ 39), the port did not (MAPQ 42); 1 of 17,000 rows. New `DpProbe.Found` is set by the three DP enumerators (end-to-end, local, checkpointed) before the first alignment is yielded. The paired path keeps its own accounting (unchanged, 768 + 2,112 pairs equal).
**F1602 (feature, done) `--dpad` verified.** `Bowtie2SearchOptions.MaxHalf` (`maxhalf`) equals the real `--dpad` on 1,320 rows (0, 1, 2, 3, 5, 8, 15, 30; end-to-end and local; gaps of 1-8 bases): no code change.
**F1603 (verified) `--gbar`, `-L`, `-i`, `--ignore-quals`, `--nofw`, `--norc`.** Round 2 (F1350) already compared them on the first record; the R19b corpus repeats them with the whole record (XM, XO, XG, NM, MD, ZS): 880 + 1,100 rows equal.
**F1604 (finding, evidence) `Heuristic` default flip (WP17, NOT flipped).** On this corpus the heuristic search equals the real binary on 17,000 / 17,000 rows, 768 / 768 pairs and (round 2) 7,212 / 7,212; it has now the `-k/-a` reporting modes and `-N 1` that F1356 / F1357 named as the gaps before a flip. Gap that remains: paired `-k/-a`. Exhaustive default vs real on the R19b rows whose options it supports (default, `--local`, `--ignore-quals`, `--gbar`; first record: POS, CIGAR, AS, XS, MAPQ, strand, alignability; 1,210 rows): **389 differ (212 alignability differences, 177 field differences among reads both align)**, where the heuristic search equals the real binary on all 1,210 (and on 17,000 / 17,000 rows of all options). The flip itself is left to WP17 (owner decision); the numbers: heuristic 17,000 + 768 + 7,212 real rows with 0 differences, exhaustive 389 / 1,210 differences on the comparable subset.

**Tests run (R19b).** Genomics tests (private build tree, test classes `SequenceAssembler_Bowtie2*`, `BowtieMapq*`, `CalculateCoverage*`, `ReadPairLinks`, `SspaceReal`; all frozen corpora): 819 / 819 passed, including the 12 new `SequenceAssembler_Bowtie2RealR19b_Tests` and the unchanged round-2 corpora (5,100 + 2,112 rows), so F1600 / F1601 did not move any earlier real-binary row; Fuzzing classes `AssemblyBowtie2*`, `AssemblyCoverage*`, `AssemblyR8Wp2*`: 32 / 32. MCP Alignment tests (`Assembly*`, `Contract*`, `Bowtie*`, `CalculateCoverage*`, `PlaceReadPairs*`): 105 / 106 (the one failure, `SpadesAssemblyTests.EstimateSpadesPairInfo_ContigLibraries_BindsAndMapsTheContigs`, is another work package's unfinished SPAdes test); the 4 new `AssemblyToolsR19bTests` and the `align_read_multi` registration check pass.

## R20c (2026-12-21): Bowtie 2 paired `-k` / `-a`, `--nofw` / `--norc` for pairs, full-record pair options, XN:i (F1900-F1913)

**Oracle.** `tools/review/oracles/B10/bowtie2_real_r20c_oracle.py` runs the distro `bowtie2` 2.5.2 (`bowtie2 2.5.2-1`, `-p 1 --reorder --show-rand-seed`) on repeat-family references (R1: 9,000 bp, R2: 6,000 bp, 216 pairs each, mates from repeat copies so that pairs have several concordant and rescue alignments) and on two N-bearing references (5,000 bp, 4-7 N runs of 1-12 bases); frozen as `bowtie2_real_r20c_oracle.jsonl.gz` (21,528 rows, 42,733 SAM records; every row keeps both mates' reads and qualities and every real record). Rows: paired `-k` / `-a` 7,560 (24 option sets: `-k 1/2/3/5/10`, `-a`, with `--no-mixed`, `--no-discordant`, `-I/-X`, `--ff`, `--no-contain`, `--dovetail`, `-N 1`, `--ignore-quals`, `--nofw`, `--norc`, `--very-sensitive`, `--local` variants), pair options on the full record 8,208 (25 option sets: `-I/-X` pairs, `--no-mixed`, `--no-discordant`, `--no-contain`, `--no-overlap`, `--dovetail`, `--ff`, `--rf`, `--local` variants), `--nofw` / `--norc` for pairs 2,160 (10 option sets), N windows 960 pair rows + 2,640 single-end rows (6 option sets).

**Sources opened (reading only, nothing compiled or run):** bowtie2 v2.5.2 `aln_sink.cpp` (`ReportingState::nextRead / foundConcordant / foundUnpaired / finish / getReport / areDone` 28-345, `AlnSinkWrap::finishRead` concordant / discordant / unpaired branches 643-1130, `selectByScore` 1478-1640), `bt2_search.cpp` (`nofw[]` / `norc[]` per mate 3308-3314 and 4366-4372, `streak` / `mtStreak` / `mxDp` / `mxUg` / `mxIter` for `-k` 3340-3365), `aligner_sw_driver.cpp` (`msink->Mmode()` tightening conditions 1455 / 1536 / 1948 / 2226, `doneConcordant`, `doneUnpaired`, `doneWithMate`), `aligner_bt.cpp` 1440-1452 and 1607 and `aligner_swsse_ee_u8.cpp` 1841-1847 (`setRefNs`), `sam.cpp` 172-175 (`XN:i`).

**Result.** Paired `-k` / `-a` 7,560 / 7,560, pair options 8,208 / 8,208, `--nofw` / `--norc` for pairs 2,160 / 2,160, N pairs 960 / 960, single end over N 2,200 / 2,200 (the 440 `--local -N 1` rows: 438 equal, 2 differ, F1913). First run before the fixes: pair `-k` local differed in 23 of 1,944 rows (PNEXT of the secondary records of a mate whose opposite mate is unaligned is the record's own POS, not the primary's), the N pair rows 443 of 960 (XN was always 0).

**F1900 (feature, done) paired `-k` / `-a`.** `AlignReadPairMulti` (new file `SequenceAssembler.Bowtie2PairedMulti.cs`); `ReportingState` with `khits`; `AlignReadPair` keeps throwing for `-k` / `-a` and names `AlignReadPairMulti`.
**F1901 (feature, done) pair `selectByScore` / YS / XS / MAPQ 255.** Records ordered by pair score with shuffled streaks; XS and the primary MAPQ come from the primary pair's summary and are repeated on every record; MAPQ 255 without a second-best pair under `-k` / `-a`.
**F1902 (feature, done) per-alignment mate rescue under `-k`.** The anchor loop of `extendSeedsPaired` reports every rescued mate while the concordant stage is open; `--tighten` is skipped with `-k` / `-a` (`msink->Mmode()` false); the `-D` streak, the extend / DP / ungapped limits and the per-range mate streak scale with k (`Bowtie2SearchOptions.EffMateStreak`).
**F1903 (feature, done) `--nofw` / `--norc` for pairs.** New `Bowtie2SearchOptions.NoReverse`; each mate's strand mask follows its orientation (`--fr`: mate 1 forward, mate 2 reverse, ...). 2,160 rows equal; the earlier guard that rejected `NoForward` for pairs is removed.
**F1904 (verified, no defect) `-I` / `-X` / `--no-mixed` / `--no-discordant` / `--no-contain` / `--no-overlap` / `--dovetail` / `--ff` / `--rf` on the full record.** FLAG, POS, MAPQ, CIGAR, PNEXT, TLEN, AS, XS, YS, XN, XM, XO, XG, NM, MD, ZS and YT of both mates equal on 8,208 rows (the earlier corpora compared FLAG / POS / CIGAR / AS / XS / MAPQ / TLEN only).
**F1905 (feature, done) `XN:i`.** The reference N count under the alignment (`ReportedAlignment.ReferenceNs`, `PairReportedAlignment.ReferenceNs`); it was a constant 0. Repro: reference with an N run, read over it: real `XN:i:2`, port `XN:i:0` (443 of 960 pair rows).
**F1906 (verified) `-d`.** `bowtie2 --help` of 2.5.2 has no `-d` (2.5.5 adds the deterministic `-k` / `-a`); it cannot be compared with the installed binary and is not implemented.
**F1913 (OPEN, measured) `--local -N 1` over N-bearing references.** 2 of 440 rows: the real binary reports a local alignment across 2-5 reference Ns (`Q143` AS 62 `26M1I14M`, `Q183` AS 63 `33M3D13M1S`), the port finds none. Not a reporting defect (no alignment at all); the seed search with `-N 1` next to reference Ns needs a separate probe.
**`Heuristic` default flip (WP17), evidence only, NOT flipped.** The heuristic search now equals the real binary on every feature of the option matrix this round covers: single end 17,000 / 17,000 (R19b), pairs 768 + 2,112 (R19b / R16), paired `-k` / `-a` 7,560, pair options on the full record 8,208, `--nofw` / `--norc` 2,160, N windows 3,600 (2 exceptions, F1913). The exhaustive default has no pair model, no seed rounds, no `-L/-i/-D/-R` and no presets, so a flip changes the placement of every caller that relies on it (`CalculateCoverage`, `PlaceReadPairs`, `BuildScaffoldLinksFromPairs`); the decision stays with the lead.


## R21b (2026-12-22): the Bowtie 2 heuristic search is the default read placement (F1520-F1529; real bowtie2 2.5.2)

**Decision (user-authorised default flip, A23-11 c).** `ReadPlacementOptions` places reads with Bowtie 2's seed-extension heuristic (`Bowtie2SearchOptions` defaults) unless `ExhaustiveSearch = true`; this reaches every default user: `CalculateCoverage`, `AlignRead`, `PlaceReadPairs`, `BuildScaffoldLinksFromPairs`, the MCP tools `calculate_coverage`, `align_read`, `place_read_pairs`, `build_scaffold_links_from_pairs`, `align_read_multi`, `align_read_pair`. The exhaustive model stays as the explicit `ReadPlacementOptions.Exhaustive` / `ExhaustiveLocal` (MCP `placementMode = exhaustive | exhaustive-local`, `align_read heuristic = false`, `build_scaffold_links_from_pairs placement = bowtie2-exhaustive`). Why: F864 (the exhaustive model aligns reads real bowtie2 leaves unaligned: 23/52 end-to-end, 13/22 local) and the equality of the heuristic with the binary on every compared axis (single end 17,000 rows R19b; pairs 768 + 2,112; `-k/-a`, `-N 1`, options on the full SAM record 21,528 rows / 42,733 records R19b/R20c).

**F1520 (default flip, code).** `ReadPlacementOptions.ExhaustiveSearch` (init, default false), static `Exhaustive` / `ExhaustiveLocal`, internal `EffectiveHeuristic` (`ExhaustiveSearch` or `Mode = Ungapped` -> null; otherwise `Heuristic ?? new Bowtie2SearchOptions()`); `Heuristic` null now means the `--sensitive` defaults, `Heuristic` together with `ExhaustiveSearch` is rejected by `Validate`. `Bowtie1Exact` (SSPACE's Bowtie 1 `-v 0` model) and `Ungapped` are exhaustive by construction. `AlignReadMulti` / `AlignReadPair` accept the plain options (they used to throw without `Heuristic`) and reject the exhaustive models (no `-k/-a`, no pair model). Fallback inputs: none are needed. Every `Validate` branch of the default heuristic parameters is satisfiable, N-bearing references and reads are covered (XN:i 960 pair + 2,200 single-end rows equal, F1905), the 22-base seed floor is the real tool's behaviour, not a failure, and the open F1913 (`--local -N 1` over N-bearing references, 2 of 440 rows) concerns an explicit `SeedMismatches = 1`, which the default does not use (`SeedMismatches = 0`), so the default has no input that throws or that is knowingly missed; F1913 itself is not touched (needs >= 200 real rows, still DOABLE).

**F1521 (caller-visible change, coverage).** New real-binary corpus `bowtie2_default_flip_coverage_real_oracle` (`tools/review/oracles/B10/bowtie2_default_flip_oracle.py coverage`; 40 random references of 250-1,200 bases, 698 reads of 30-150 bases: exact, 1-5 mismatches, 1-3-base indels, indel + mismatches, unaligned noise, both strands; real `bowtie2 -p 1 --reorder -f`, depth from the M columns of the primary records, 519 aligned reads, no tied reads). `CalculateCoverage(reference, reads, 1)` (default) equals the real depth in 40/40 cases. The exhaustive model aligns 78 more reads that real bowtie2 leaves unaligned (597 against 519, default-only reads: 0), the 519 reads both align are identical in position, CIGAR, score and strand, and the depth arrays of the two models differ in 34 of the 40 cases.

**F1522 (caller-visible change, scaffold links).** `readpairs_links_oracle` (R1-WP27b, 34 random cases, expectations from a brute-force Hamming model with <= 4 substitutions and `-m 1`): the links of 15 of the 34 cases change when the placement default changes (exhaustive -> heuristic). `readpairs_links_real_oracle` holds the same 34 inputs with the placements taken from the real bowtie2 on the multi-contig index (a mate is used when it aligns and has no `XS:i`), then the same SSPACE transcription: 20 cases with links, 15 differ from the Hamming corpus, and the default equals it in 34/34; the old corpus is the explicit `Exhaustive` test (34/34). `SspaceReal_Tests` (SSPACE 2.1.1, `Bowtie1Exact` / `PlaceReadPairsSspace`) and `SspaceFeatures` are unchanged (the F1744 measurement was for flipping the placement to `Bowtie1Exact`, which is not done: the default stays a Bowtie 2 model).

**F1523 (MCP).** `placementMode` of `calculate_coverage` / `place_read_pairs` / `align_read` accepts `exhaustive` and `exhaustive-local`; `align_read heuristic` defaults to true (false = exhaustive); `build_scaffold_links_from_pairs placement`: `bowtie2` (heuristic default), `bowtie2-exhaustive`, `bowtie1-exact`, `sspace`. `align_read_multi` / `align_read_pair` reject the exhaustive modes with ArgumentException. Descriptions, `docs/mcp/tools/alignment/{calculate_coverage,align_read,place_read_pairs,build_scaffold_links_from_pairs}.{md,mcp.json}` updated (the 39-base gapped example of `calculate_coverage` became a 90-base read verified with real bowtie2: `45M1D45M`, AS -8). MCP tests: 4 of 362 changed (`CalculateCoverageTests`), `ReadPairsMultiKTests` 0, new `AssemblyToolsR21bTests` (3).

**F1524 (behaviour notes the flip exposes, all real-tool facts verified with bowtie2 2.5.2).** (a) A read needs an exact 22-base seed (`-L 22`) beside a gap or between mismatches: a 31-base read with a mid-read deletion is unaligned (0/20 random cases aligned; the 90-base form 20/20); a 20-base read with 2 mismatches is unaligned. (b) A read equal to its reverse complement aligns twice (once per strand): `ACGT` on `TTACGTTT` gives POS 3, MAPQ 1, `XS:i:0` = `AS:i:0`, so `excludeMultiMapped` drops it (the exhaustive model counted one locus). (c) Reads that tie between loci are placed on a locus drawn from the read's own random stream (`readName` empty in `CalculateCoverage`; use `excludeMultiMapped` or the exhaustive model for the leftmost rule). (d) Short toy reads (4-5 bases) tie on both strands more often than the old tests assumed (`TTGCA` also matches as `TGCAA`).

**F1525 (performance, measured, Release).** 200 reads of 100 bases with 0-3 mismatches, one `CalculateCoverage` call: reference 10 kb / 50 kb / 100 kb: default 285 / 148 / 187 ms (the suffix array is built once per call and cached per reference), exhaustive 5.5 s / 29.5 s / 56 s (no seed exists for a read with 0-3 mismatches at the 24-point budget, so the pigeonhole windows cover the whole reference). Test `CalculateCoverage_Default_ScalesToA300KbReference_With3000Reads`.

**F1526 (tests re-baselined, 23 failing tests of the 1,158-test gate class set + 4 MCP).** Where the test is about the exhaustive model (seed index equals the full scan, independent Python DP, pysam depth corpus `gapped_cover_oracle`, leftmost tie rule, 39-base gapped reads) the explicit `ReadPlacementOptions.Exhaustive` is passed with a comment; where the expectation is model independent it is unchanged; where it described a hand-worked example the data were made unambiguous or `includeReverseComplement: false` was used; the expectation that real bowtie2 contradicts (palindrome unique) is replaced by the real value. No invariant was weakened. Not changed by this WP: `MultiK_RandomInputs_HoldInvariants`, `ScaffoldingJumps_MatchOracle`, `Scaffolding_JoinsAcrossACoverageHole_WithNGap` fail on the concurrent R21a Velvet/Pebble edit, not on placement.

**Oracle.** `tools/review/oracles/B10/bowtie2_default_flip_oracle.py` (`coverage OUT`, `links OLD NEW`); apt `bowtie2 2.5.2-1`, `samtools` not needed (depth from the CIGAR M columns, equal to `samtools depth` without `-J`). Sources opened as text: bowtie2 2.5.2 `aln_sink.cpp`/`bt2_search.cpp` (already, F864/F1604); no new third-party source.

## R22c (2026-12-22): Bowtie 2 index over the joined text of the N-free fragments (F1913 closed, F2180-F2183)

**Sources opened (text only).** bowtie2 2.5.2 (tag `v2.5.2`, raw files): `bt2_idx.cpp` (`Ebwt::joinedToTextOff`: binary search over the fragment starts `rstarts()`, `straddled` when `off + qlen > upper`, rejected only with `rejectStraddle`), `aligner_sw_driver.cpp` (`extendSeeds`: `joinedToTextOff(..., eeMode, straddled)`, `tidx == OFF_MASK` -> `continue`; the debug seed check runs only for `!eeMode && !straddled`), `bt2_search.cpp` (`multiseedSearchWorker`: round loop, `shs[mate].empty()` -> done).

**F1913 / F2180 (defect, fixed; broader than the open item).** `bowtie2-build` indexes the JOINED text of the N-free fragments (every N / IUPAC run removed). A seed can therefore match across a removed run, the seed result of that round is not empty, the multiseed loop goes on to the next round, and an extension of such a straddling hit is framed on the diagonal of its first fragment. The port indexed the text with the N characters in place, so seeds never matched across an N run: reads equal to the joined text, or reads whose only seed hit straddles a run, got no seed hit (`hits.Count == 0` ended the round loop). Repro: reference `...ATACAATAGNNGTAATGATAACGTATGCTCATGACCC...`, read `ATAGGGGTAATCATAACGTATGCTCATTGACCCACAGTGGA`, `--local -N 1`: real `26M1I14M` AS 62 XN 2, port unaligned (the window 5..24 `GGTAATCATAACGTATGCTC` matches the joined text `ATAG|GTAAT...` with one mismatch across the removed `NN`; the round is not empty and round 1 seeds window 7 which aligns). Real intervals `-i C,k,0` k = 1, 2, 3, 5, 6, 7 find it, k = 4, 10, 21 do not (probe with the real binary).

**F2181 (rules ported).** `Bowtie2Index` is built over the joined text (`Text`, `Sa`) with the fragment starts; `RefOffset(joinedPos, qlen, rejectStraddle, out straddled)` = `joinedToTextOff`. End-to-end hits (exact / 1-mismatch up front, `ExtendEndToEnd`) reject a straddling hit (`continue`, the iteration is spent); seed extension (`ExtendSeeds`) keeps it and uses the reference offset of its first character (`refoff = toff - rdoff`). The extension lengths (`ExtensionLengths`) run on the joined text, as `SwDriver::extend` does on the BWT. An all-N reference gives an empty index (guard added).

**F2182 (fresh real rows).** Oracle `tools/review/oracles/B10/bowtie2_real_r22c_oracle.py`, frozen `bowtie2_real_r22c_oracle.jsonl.gz`: 4 references of 5,000 bases with 6-10 N runs of 1-12 bases, 250 reads each (half of them junction reads = left flank + right flank with the run DELETED, half windows around a run; 0-3 mismatches, 0-1 indels; both strands), 5 option sets (`--local -N 1`, `-N 1`, `--local -N 1 -k 3`, `--local`, defaults) = 5,000 rows with the full SAM record (FLAG POS MAPQ CIGAR AS XS XN XM MD NM). Before the change 273 of 5,000 rows differed (`--local -N 1` 42, `-N 1` 63, `--local -N 1 -k 3` 42, `--local` 57, defaults 69 of 1,000 each); after, 0. The 440 `--local -N 1` rows of the R20c corpus: 0 differ (the 2 exceptions of F1913 closed; the R20c test no longer skips them).

**F2183.** The straddling hit also affected `-N 0` (57 `--local` and 69 default rows): F1913 was the `-N 1` face of a general defect of the index text, not of the one-mismatch seed search.

## R32d: very short tied reads; reusable index

- **Audit item D9 (tied 2-4 base placements):** fixed earlier by F2662 (suffix array: end of text after every base). Oracle `tools/review/oracles/B10/bowtie2_short_ties_real_oracle.py`, apt bowtie2 2.5.2, references with N / IUPAC codes, 2-6 base reads, end-to-end and `--local`: seeds 5511, 5512 and 1-6, 96,000 reads, 0 differences. With the F2662 ordering reverted (private copy) seeds 5511+5512 give 819 differences in 24,000 reads. Frozen: seed 5511, 24 references x 100 reads (46 rows differ with the old ordering).
- **`Bowtie2ReferenceIndex` (B15 R2-A6):** the suffix array is built once; `AlignRead` / `AlignReads` / `AlignReadMulti` / `AlignReadPair` / `AlignReadPairMulti` equal the static methods (tested, also concurrently).

## R33b: `--score-min` with one to three tokens (bowtie2 2.5.2)

Sources read as text (tag v2.5.2): `bt2_search.cpp` (`ARG_SCORE_MIN`, match-bonus check), `aligner_seed_policy.cpp` (`PARSE_FUNC`, `MIN=`), `simple_func.h`, `tokenize.h`. Oracle `tools/review/oracles/B10/bowtie2_scoremin_real_oracle.py` (apt bowtie2 2.5.2): 25 forms x end-to-end/local, corpus `bowtie2_scoremin_real_oracle.jsonl.gz`. Examples (aligned reads of 30): `C` end-to-end 10 (constant -0.6), local 21 (constant 20); `C,-20` end-to-end 20, local rejected ("match penalty is greater than 0 ... --score-min ... can be less than or equal to zero"); `-0.6`, `,L`, `L,1,2,3`, `Q,1` rejected.

## B10 P31 (2027-01-01): per-read seed of unnamed reads (A22b-1)

Reference: bowtie2 2.5.2 names a read without a name by its 0-based ordinal before `genRandSeed` (`pat.cpp`, `finalize`); both mates of pair i get i. The library seeded `""`, so
the reported locus of a multi-mapping read differed from bowtie2. Now `AlignRead`, `AlignReadMulti`, `AlignReadPair(Multi)` default to `"0"`, `AlignReads` and `CalculateCoverage`
to the read index, `PlaceReadPairs` to the pair index; an empty name counts as none. Oracle `tools/review/oracles/B10/unnamed_read_seed_real_oracle.py` (real tool, `-r` input,
`--show-rand-seed`): 40 references with repeated units, 480 single reads (POS, MAPQ, strand) and 480 mates (POS, MAPQ, strand, ZS) equal;
corpus `unnamed_read_seed_real_oracle.jsonl.gz`.

## B10 P33 (2027-01-01): soft-clip redundancy, gap left-alignment, paired search (F6201-F6212)

Sources read as text (BenLangmead/bowtie2 tag v2.5.2, nothing built or run): `aligner_result.cpp` (`RedundantAlns::add` / `overlap`, `AlnRes::setShape`, `StackedAln::init` / `leftAlign`), `aln_sink.cpp`, `sam.cpp`, `aligner_sw_driver.{cpp,h}`, `bt2_search.cpp`, `read.h`, `random_util.h`.
Oracle: apt bowtie2 2.5.2, `tools/review/oracles/B10/bowtie2_p33_real_oracle.py` -> `TestData/Assembly/bowtie2_p33_real.jsonl.gz` (315 reads / pairs, 2,342 records; FLAG, POS, MAPQ, CIGAR, AS, XS, MD, TLEN, PNEXT, XO).

| ID | Reference behaviour | Before |
|----|---------------------|--------|
| F6201 | `setShape` subtracts the left clip from the edit positions, `RedundantAlns` walks absolute rows: gaps act `clip` rows early, or never when the first edit lies below the clip | cells of the true alignment; `--local --ma 5 -a` repro 21 records, bowtie2 20 |
| F6202 | `leftAlign(false)` on every record; `XO`/`XG`/`NM` from the edits | a gap needed two `M` columns in front and slid to a fixed point |
| F6203 | `nextRead`: one `redAnchor_` per pair | one per mate; identical mates with `--ff -I 100` reported discordant, bowtie2 FLAG 73/133 |
| F6204 | `prm` per pair: `nExIters` / `nExDps` / `nExUgs` / `nMateDps` | per mate, mate DPs not counted |
| F6205 | `doneConcordant()`: no further opposite-mate alignment | all were enumerated (extra random draws and redundancy cells) |
| F6206 | DP with candidates but no reported alignment: `mateStreaks_[i]++` | not counted |
| F6207 | `minsc == perfectScore` returns before `prioritizeSATups` | random draws first |
| F6208 | `ominsc` is `minsc[mate^1]`, passed by reference (tightened) | the untightened score |
| F6209 | `-D 0` keeps 15 (`failStreakTmp > 0`), `-R 0` runs no seed round | both rejected |

Also ported: the `doneWithMate` test before the second mate's extension of a seed round. No input was found on which F6204, F6207 or F6208 alone changes a record.

Differential runs (differing items, library of 1b58df9f5 -> now):

| Inputs | Items | Before | After |
|--------|-------|--------|-------|
| local single reads, tandem repeats, `--ma 3/4/5`, `-a` / `-k` / cheap gaps (generator seeds 1, 2, 4) | 9,000 | 588 | 0 |
| the same and the two mixed-option generators of the B10 audit, seeds 7-24 (F6201/F6202 build) | 194,400 | - | 0 |
| B10 audit pairs with sampled options, default reporting | 10,000 | 23 | 1 |
| the same pairs with `-k` / `-a` | 10,000 | 20 | 0 |
| tandem-repeat pairs, 7 option sets, seeds 1-6 | 6,300 | 231 | 6 |

### The seven remaining pairs (F6210-F6212)

Traced with the installed binary's own counters (`--met-file`: seed ranges and elements, extension and mate DPs, backtraces) against the same counters in an instrumented private build.

| ID | Reference behaviour | Before | Pairs |
|----|---------------------|--------|-------|
| F6210 | `searchSeedBi`: in single-row mode inside a zone with an unused mismatch, `mapLF1(ntop, tloc)` takes the row by reference; the exact extension then rejects `ntop == _zOff`. Under `-N 1` an exact seed hit that ends the joined text is lost when one row matches the seed without its last base | the hit was reported: one range more, so three more `rankSeedHits` draws (not under `-a`) | audit seed 1371 pair 4 |
| F6211 | `doneWithMate` before the 1-mismatch extension of a mate | only `done[mate]`: `sort1mmEe` drew random numbers for a finished mate | 5 tandem pairs |
| F6212 | `uniquenessFactor` adds offset by offset, forward then reverse complement | all forward terms first: equal seed multisets tied bit for bit, and the other mate was extended first (under `-a` a different record SET: 190 against 566 records) | 1 tandem pair and one `-a` pair (generator seed 11) |

F6210 on the binary (`--met-file`, single 22-mers, `-N 1`): `NRange` 0 for a seed ending the text, 1 one base before it, unchanged for a second occurrence elsewhere, and `-N 0` finds it.

Differential runs after F6210-F6212 (all 0 differences): the four paired sets above (20,000 audit runs, 6,300 generated pairs); 20,000 audit runs on new seeds (2000-2399); tandem pairs seeds 7-24 (18,900);
reads at the two ends of the reference with `-N 1` / `-k` / `-a` / `--local` (28,800 single, 28,800 paired records; the library of 1b58df9f5 differs on 3 and 55 of the first 9,600 each).

## B10 audit p43 — paired scoring options and extreme arguments

- `align_read_pair` now takes `--rdg --rfg --ma --score-min --gbar --dpad --no-exact-upfront --no-1mm-upfront`.
  Differential against `bowtie2` 2.5.2: `tools/review/oracles/B10/bowtie2_paired_scoring_mcp_oracle.py`, seed 43001, 600 runs,
  1200 mate records (991 aligned), 0 differing runs (position, CIGAR, AS, MAPQ, TLEN, FLAG).
- `-R` far beyond the seed interval looped over every round (bt2_search.cpp bounds it: `nrounds = min(-R, interval)`).
- Penalties / match bonus above 32767 are refused (`open + extend` wrapped `int`).
