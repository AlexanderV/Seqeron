---
type: concept
title: "Repetitive element detection and classification"
tags: [annotation, algorithm]
mcp_tools:
  - find_repetitive_elements
  - find_repetitive_regions
  - find_tandem_repeats
  - tandem_repeat_summary
sources:
  - docs/Evidence/ANNOT-REPEAT-001-Evidence.md
  - docs/Validation/reports/ANNOT-REPEAT-001.md
  - docs/algorithms/Annotation/Repetitive_Element_Detection.md
  - docs/Evidence/GENOMIC-TANDEM-001-Evidence.md
  - docs/algorithms/Genomic_Analysis/Tandem_Repeat_Detection.md
  - docs/algorithms/Repeat_Analysis/Tandem_Repeat_Detection.md
  - docs/Evidence/REP-STR-001-Evidence.md
  - docs/algorithms/Repeat_Analysis/Microsatellite_Detection.md
  - docs/Evidence/RNA-INVERT-001-Evidence.md
  - docs/algorithms/RnaStructure/Inverted_Repeats.md
  - docs/Validation/reports/GENOMIC-REPEAT-001.md
  - docs/Validation/review-2026-09/B11.md
source_commit: 0e9784b971a9906244d67748d1e24b1e56eea651
created: 2026-07-09
updated: 2026-12-21
graph:
  relationships:
    - predicate: relates_to
      object: concept:test-unit-registry
      source: annot-repeat-001-evidence
      evidence: "Test Unit ID: ANNOT-REPEAT-001 ... Algorithm: Repetitive Element Detection and Classification (tandem repeats, inverted repeats, repeat-class assignment)"
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:test-unit-registry
      source: genomic-tandem-001-evidence
      evidence: "Test Unit ID: GENOMIC-TANDEM-001 ... Algorithm: Tandem Repeat Detection (GenomicAnalyzer.FindTandemRepeats); duplicate Registry entry resolved by consolidation with REP-TANDEM-001"
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:test-unit-registry
      source: rep-str-001-evidence
      evidence: "Test Unit ID: REP-STR-001 ... Algorithm: Microsatellite / Short Tandem Repeat (STR) detection — perfect (default) and approximate/imperfect/interrupted (opt-in, Tandem Repeats Finder model)"
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:test-unit-registry
      source: rna-invert-001-evidence
      evidence: "Test Unit ID: RNA-INVERT-001 ... Algorithm: RNA Inverted Repeats (potential stem regions) — the W G W̄ᴿ IUPACpal model in the RNA secondary-structure family"
      confidence: high
      status: current
---

# Repetitive element detection and classification

> **Updated 2026-11-25 (B11 F14–F17, F39).** `FindRepetitiveElements` now delegates to `RepeatFinder`: tandem repeats are **maximal runs** of a primitive ACGT unit
> (1–60 bp; one report per run, not per rotation; runs of N excluded) via `FindMicrosatellites` (F14); inverted repeats are **maximal stems** (EMBOSS `palindrome` model, arm ≤ 100, loop 0–100; no
> sub-stems, N never pairs) via `FindInvertedRepeats` (F15), with minimum arm 1 as in EMBOSS (F39); `ClassifyRepeat` checks both strands with an ACGT simple-repeat fallback (F16) and has a
> Smith-Waterman-Gotoh scored-homology overload (F17). The exact-substring / 50-nt-loop-cap statements below describe the pre-B11 code. Report: `docs/Validation/review-2026-09/B11.md`.


Finding and typing the repeated substrings that make up a large fraction of genomes. Seqeron's
repeat analyzer covers three distinct sub-problems, each with its own source-backed definition,
validated together as [[annot-repeat-001-evidence|ANNOT-REPEAT-001]]. This page is the shared
anchor for the whole **repeats / tandem family** — sibling units (GENOMIC-REPEAT,
GENOMIC-TANDEM, microsatellite/STR, low-complexity, etc.) should link here rather than
re-deriving the same definitions. See [[test-unit-registry]] for how units are tracked and
[[algorithm-validation-evidence]] for the evidence-artifact pattern.

The `RepeatFinder` sibling [[direct-repeat-detection]] handles the fourth,
same-orientation **dispersed** case (`RepeatFinder.FindDirectRepeats`, REP-DIRECT-001):
two identical copies in the same 5'→3' orientation separated by a configurable spacer —
distinct from the head-to-tail *tandem* and reverse-complement *inverted* sub-problems
defined below. The reverse-complement case has a *third* `RepeatFinder` implementation,
[[inverted-repeat-detection]] (`RepeatFinder.FindInvertedRepeats`, REP-INV-001): DNA-only,
**exact** left/right arm reverse-complement matching with an explicit `CanFormHairpin`
(loop ≥ 3) flag — distinct from the imperfect IUPACpal `W·G·W̄ᴿ` annotation model (§2 below)
and the RNA-INVERT-001 stem model.

The general longest-repeated-substring + all-repeats enumerator
(`GenomicAnalyzer.FindLongestRepeat` = deepest suffix-tree internal node;
`GenomicAnalyzer.FindRepeats` = every distinct substring occurring ≥ 2 times) is the
sibling **GENOMIC-REPEAT-001** unit. Its two-stage validation verdict is recorded in
[[genomic-repeat-001-report]] — **Stage A PASS, Stage B FAIL → FIXED, End-state CLEAN**:
the review found `FindRepeats` emitted only the maximal adjacent-pair LCP and dropped
shorter repeated prefixes (`ACGTACGTTTTTACGT`@3 returned 5 of the 8 true repeats), a
real completeness defect fixed this session and locked with a brute-force-sourced
regression guard (full suite 6571/0).

## The three sub-problems

### 1. Tandem repeats (head-to-tail)

A **tandem repeat** is a motif whose copies are directly adjacent with no intervening sequence —
a *head-to-tail* arrangement (e.g. `ATTCG ATTCG ATTCG`). The minimum is **two** adjacent copies;
a motif occurring once is not a tandem repeat. By repeat-unit length:

- **Microsatellite / STR** — 1–6 bp unit (Simple_repeat).
- **Minisatellite** — 10–60 bp unit.
- **Satellite** — larger units.

**Primitive-unit rule:** the shortest period is the canonical unit. `AAAAAA` is the
mononucleotide `A` repeated, not the dinucleotide `AA` or trinucleotide `AAA` — reporting a
non-primitive unit double-counts. This is the **annotation `RepeatAnalyzer` convention**
([[annot-repeat-001-evidence|ANNOT-REPEAT-001]]).

**Two entry points, different period handling.** Seqeron detects tandem repeats through two
methods over the same **exact-copy** model. `GenomicAnalyzer.FindTandemRepeats`
([[genomic-tandem-001-evidence|GENOMIC-TANDEM-001]], a consolidated duplicate of
REP-TANDEM-001) is a brute-force detector that does **not** canonicalize competing periods:
a run like `AAAA` is reported once per unit-length interpretation meeting the threshold
(period 1 ×4 *and* period 2 ×2). The annotation `RepeatAnalyzer` path instead applies the
primitive-unit rule above. Both of these default paths are **exact** — they report only
head-to-tail copies with no substitutions or indels, and over exact repeats both match the
formal definition (period = unit length, copy number ≥ 2). The *approximate* tandem copies of
Benson's Tandem Repeats Finder (1999) — interrupted / imperfect tracts — are covered by a
separate **opt-in** detector; see *Approximate STR detection* below. The exact-only default
was historically a Framework/Simplified [[research-grade-limitations|limitation]]; the opt-in
approximate path closes that gap for the microsatellite/STR case.

**Aggregation view (`RepeatFinder.GetTandemRepeatSummary`).** Alongside the per-hit
detectors, the REP-TANDEM-001 spec exposes a *summary* helper —
`RepeatFinder.GetTandemRepeatSummary(DnaSequence, int minRepeats = 3)` — that returns a single
`TandemRepeatSummary` record rather than an enumerable. It validates `sequence`
(`ArgumentNullException` on null) and delegates straight to `FindMicrosatellites(sequence, 1, 6,
minRepeats)` (whose `minRepeats` floor of `2` it inherits), then rolls the resulting 1–6 bp
microsatellites into aggregate totals: total repeat count, total repeat bases, percent of
sequence covered, longest repeat, most-frequent repeat unit, plus dedicated per-class counts. An
empty sequence yields zero totals and `0%` coverage. **Two scope caveats fall out of the
delegation:** (a) the summary sees only 1–6 bp units, so the minisatellite/macrosatellite tandems
that `GenomicAnalyzer.FindTandemRepeats` can still detect are excluded from it; (b) the named
per-class count fields stop at **tetranucleotide**, so penta- and hexanucleotide repeats feed the
totals and bases but receive no dedicated output field. It therefore inherits the
`IsRedundantUnit` primitive-unit filtering and contained-interval suppression of
`FindMicrosatellites`, not the period-ambiguous behaviour of `FindTandemRepeats`.

#### Perfect STR detection (`RepeatFinder.FindMicrosatellites`)

The default microsatellite detector — the REP-STR-001 *spec's* primary entry point,
`RepeatFinder.FindMicrosatellites` in
`src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RepeatFinder.cs` — is a **third** exact-copy
path (distinct from `GenomicAnalyzer.FindTandemRepeats` and the annotation `RepeatAnalyzer`),
specialised to the 1–6 bp microsatellite window. Four overloads share one model: `DnaSequence`
and raw-`string` inputs, each with a cancellable `(CancellationToken, IProgress<double>)` variant
(progress `0.0→1.0` over processed candidate positions; the cancellable path polls the token).
`DnaSequence` overloads throw `ArgumentNullException` on null; string overloads uppercase
(`ToUpperInvariant`) and yield nothing for null/empty. `minUnitLength` (default `1`, rejected
`< 1`), `maxUnitLength` (default `6`, rejected `< minUnitLength`), and `minRepeats` (default `3`,
rejected `< 2`) are validated on every overload. Each hit is a `MicrosatelliteResult` — `Position`
(0-based), `RepeatUnit`, `RepeatCount`, `TotalLength` (= unit length × count), and a `RepeatType`
(mono/di/tri/tetra/penta/hexanucleotide) assigned by `ClassifyRepeatType` on the unit length.

**Canonicalization, not exhaustive enumeration.** Two filters shape the output. `IsRedundantUnit`
skips a candidate motif that is itself a repetition of a smaller subunit (`ATAT`, `CAGCAG` are
never reported as their own units — the primitive-unit rule above, enforced at motif-extraction
time). Contained-interval suppression drops a new hit only when its `(Start, End)` lies **fully
inside** an already-reported interval; this is deliberately **narrower than a blanket non-overlap
rule** (spec §5.4 Deviation 1), so two partially-overlapping repeats where neither contains the
other can both be reported. The opt-in `FindApproximateTandemRepeats` reuses
[[global-alignment-needleman-wunsch|`SequenceAligner.GlobalAlign`]] for its per-window alignment.
Cost: perfect detection is `O(n · U · R)` (U = searched unit-length range, R = mean copies while
extending, output `O(k)` intervals); the approximate TRF scan is `O(n² · P · L²)` worst case (one
alignment per (start, period, window)) — deterministic, exhaustive, sized for short tracts, not
whole genomes.

#### Approximate STR detection (Benson TRF model)

The opt-in `FindApproximateTandemRepeats` + `ComputeBernoulliStatistics`
([[rep-str-001-evidence|REP-STR-001]]) implement the *approximate*-repeat model of Benson's
**Tandem Repeats Finder** (1999): "two or more contiguous, **approximate** copies of a
pattern". Where the exact detectors *fragment* an interrupted tract into short perfect runs,
this path reports it as **one** repeat with quantified imperfection. Per reported repeat it
records the TRF statistics — period size, copy number, consensus size (built by **majority
rule** over period-aligned columns, so `ConsensusSize == Period` in the subset), **percent
matches** and **percent indels** (as a fraction of total alignment columns), and an alignment
**score** using the recommended TRF weights match `+2`, mismatch/indel `−7`. Only repeats
scoring at least `Minscore` (default **50**, ≈25 aligned chars) are reported.

Worked oracle: `CAGCAGCAGTAGCAGCAG` (copy 4 `C→T`) → one period-3 repeat, `CAG`×6, 17 match /
1 mismatch, score `17·2 − 7 = 27`, 94.4% matches; the perfect detector reports only `CAG`×3.
A single-base deletion tract scoring 51 clears the default gate; a below-50 tract does not.

`ComputeBernoulliStatistics` adds Benson's statistical layer: alignment of two **adjacent**
copies is modelled as *n* independent Bernoulli trials (heads = match), yielding **PM**
(matching probability = average percent identity between adjacent copies) and **PI** (indel
probability), with defaults **PM = 0.80 / PI = 0.10**. These adjacent-copy statistics are
deliberately *distinct* from the consensus-based percent-matches (e.g. adjacent PM `13/15` vs
consensus `17/18` for the tract above), exactly as Benson specifies ("between adjacent copies
… not … the consensus pattern"). The expected-matches moment `E[heads] = PM·d` is reproduced;
the probabilistic **k-tuple seeding** (`R(d,k,pM)` / `W(d,pI)` 95% percentiles from
non-redistributable simulation tables) is **not** — a deterministic exhaustive (start, period)
scan replaces it, a documented [[research-grade-limitations|research-grade residual]] that
changes which windows are examined, not the statistics of a reported repeat.

### 2. Inverted repeats (reverse-complement arms)

An **inverted repeat** (IR) is a left arm `W` followed downstream by its reverse complement.
Following IUPACpal (Hampson et al. 2021), an IR has the form **W W̄ᴿ** (perfect, ungapped), or
**W G W̄ᴿ** for a gapped IR with a spacer/loop `G`, `|G| ≥ 0`. An **imperfect** IR allows up to
`k` mismatches: Hamming distance `δ_H(W, W̄ᴿ) ≤ k`.

- **Zero gap ⇒ palindrome.** When `|G| = 0` the composite is an even-length reverse-complement
  palindrome (e.g. `GAATTC` → arm `GAA`, revcomp arm `TTC`) — detected by the dedicated zero-loop
  scanner [[palindrome-detection]] (`RepeatFinder.FindPalindromes`, REP-PALIN-001), distinct from
  the loop-bearing `FindInvertedRepeats`.
- Detection parameters: minimum arm length, maximum arm length, maximum gap, maximum mismatches.

The **RNA** flavour of this exact `W G W̄ᴿ` model — antiparallel complementary arms that form a
potential **stem-loop** — lives in the RNA secondary-structure family as test unit
RNA-INVERT-001 ([[rna-invert-001-evidence]]; primary spec
`docs/algorithms/RnaStructure/Inverted_Repeats.md`, status *Complete*, B12 F22 2026-09): same IUPACpal definition,
but the arm pairing is the RNA base-pairing rule of [[rna-base-pairing]] (ViennaRNA `CanPair`: A·U, G·C and the G·U wobble; `T` read as `U`;
ambiguity codes never pair) and a non-zero loop is the default (the object is then a stem-loop, cf. [[pre-mirna-hairpin-detection]] /
[[rna-dot-bracket-notation]]). The unit is now the **RNA entry point of the one stem engine** (`RepeatFinder.FindInvertedRepeats`, REP-INV-001,
EMBOSS `palindrome` model): the former private search was a second, weaker implementation and was **removed**; the optional `maxMismatches`
(interior mismatches, IUPACpal `k`) and `allowWobble` parameters are exposed, and the gapped / scored einverted model is
`RepeatFinder.FindInvertedRepeatsScored`.

**Implementation surface (`RnaSecondaryStructure.FindInvertedRepeats`).** The entry point is
`RnaSecondaryStructure.FindInvertedRepeats(string sequence, int minLength = 4, int minSpacing = 3, int maxSpacing = 100,
int maxMismatches = 0, bool allowWobble = true)` in `src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs` (MCP
`find_rna_inverted_repeats`), returning a list-materialised `IEnumerable<(int Start1, int End1, int Start2, int End2, int Length)>` — 0-based
**inclusive** arm bounds and the common arm `Length`, ordered by `Start1` then `Start2`. It normalises (upper case, `U`→`T`) and delegates to
`RepeatFinder.FindMaximalStemsUpper` ([[inverted-repeat-detection]]'s engine):

- **Pairing rule.** ViennaRNA `CanPair` (A·U/T, G·C, G·U; `allowWobble: false` = A·U/T, G·C); N / R / Y / … never pair. The earlier strict
  Watson-Crick + IUPAC complement (which made N·N, S·S, W·W and any non-IUPAC character self-pair, and had no G·U) was a defect and is gone.
- **Reported set = every maximal stem.** A stem `(s1, s2, m)` has all pairs pairing, `m ≥ minLength`, loop `∈ [minSpacing, maxSpacing]`; it is
  dropped only if contained **in both arms** of another stem (EMBOSS `palindrome` nesting filter, exact test `IsContainedInShiftedStem`), so each
  reported stem is outward- and inward-maximal and alternative pairings sharing bases are all kept. The earlier greedy longest-first
  non-overlap rule is **removed**: `GGGGAAACCCCAAAGGGG` now gives `(0,3,7,10,4)` and `(7,10,14,17,4)` (the greedy rule kept one);
  `UUUUAAAAAAAA` gives two stems `(0,3,7,10,4)`, `(0,3,8,11,4)`.
- **Mismatches.** `maxMismatches = k > 0` allows at most k interior mismatches (outer and inner pairs pair), EMBOSS `palindrome -nummismatches` walk;
  `GGAGGAAACCACC`, minLength 5: k = 0 → none, k = 1 → `(0,4,8,12,5)`. Negative k → `ArgumentOutOfRangeException`; the legacy no-throw contract
  for other out-of-range sizes is kept.
- **Cost / checks.** O(n · maxSpacing · m) time for k = 0, O(#stems) space. Verified against an independent brute-force oracle on 12 000 random
  cases (0 mismatches) and equal to `RepeatFinder.FindInvertedRepeats` on 600 random strings (test
  `FindInvertedRepeats_EqualsRepeatFinderCanonicalEngine`). Worked oracle: `FindInvertedRepeats("UUACGAAAAAACGUAA")` → `(0, 4, 11, 15, 5)`.
  The suffix tree was not used (reverse-complement extension over a bounded loop window is not exact-substring enumeration).

### 3. Repeat-class assignment

Assigning a query to a repeat class from the RepeatMasker/Repbase vocabulary:
**SINE, LINE, LTR, DNA** (DNA transposons), **Satellite, Simple_repeat, Low_complexity,
Small RNA, Unclassified/Unknown**. RepeatMasker itself classifies by *homology* — best
Smith-Waterman-Gotoh match above a score threshold against the Repbase library — and returns
Unknown when nothing matches.

## Deviation: classification is exact-substring, not scored alignment

Seqeron's `ClassifyRepeat(sequence, repeatDb)` **does not** run Smith-Waterman against a curated
Repbase library (out of scope for one unit). Instead it screens the query for library elements
**exactly contained** within it (element ⊆ query, one-directional) and assigns the class of the
**longest** such match; with no match it falls back to motif-size Simple_repeat classification,
else Unknown. Only the *matching relaxation* (exact substring vs. scored homology) is assumed —
the class vocabulary is source-backed. The one-directional containment prevents a trivially short
query from being forced into a class just because a longer consensus happens to contain its
letters. Documented as a Framework/Simplified [[research-grade-limitations|limitation]], not an
invented constant. The one-directional fix was **not** cosmetic: the two-stage validation
([[annot-repeat-001-report|ANNOT-REPEAT-001 report]], ledger row 58) found and fixed a real
defect here — the original bidirectional `query.Contains(element) || element.Contains(query)`
misclassified a 1-bp query (`ClassifyRepeat("A", …)` → `"SINE/Alu"`) because a longer consensus
contained those letters; RepeatMasker instead screens the query *for* library elements.

## Structural invariants (good test oracles)

- Every reported tandem repeat's `sequence` equals `input[start..end]` and is an integer number
  of unit copies.
- IR arms are exact reverse complements (within `k` mismatches for imperfect IRs).
- Reported spans are half-open `[start, end)` (the worked example `ATTCGATTCGATTCG` → unit
  `ATTCG`, 3 copies, span `[0, 15)`).

See also [[repeat-library-annotation]] for annotation against a user-supplied Dfam / RepeatMasker library (F69; nothing embedded or downloaded).
