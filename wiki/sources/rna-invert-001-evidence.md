---
type: source
title: "Evidence: RNA-INVERT-001 (RNA inverted repeats / potential stem regions — antiparallel complementary arms)"
tags: [validation, rna]
doc_path: docs/Evidence/RNA-INVERT-001-Evidence.md
sources:
  - docs/Evidence/RNA-INVERT-001-Evidence.md
source_commit: 34cb07b19
ingested: 2026-07-10
created: 2026-07-10
updated: 2026-12-09
---

# Evidence: RNA-INVERT-001

The validation-evidence artifact for test unit **RNA-INVERT-001** — **RNA inverted
repeats** (the stem-forming, antiparallel **reverse-complement arms** that make a
potential stem-loop), on `RnaSecondaryStructure` in the RNA secondary-structure family.
It is one instance of the templated per-algorithm
[[algorithm-validation-evidence|evidence artifact]] pattern; [[test-unit-registry]]
tracks the unit.

**No new concept is warranted — this is a reuse.** An inverted repeat is *exactly* the
`W G W̄ᴿ` model already synthesized on the repeats-family anchor
[[repetitive-element-detection]] (its *Inverted repeats* section, from the same IUPACpal
source); the RNA twist is only that the arm complement is the RNA base-pairing rule
(ViennaRNA `CanPair`: A·U, G·C, G·U wobble; T read as U) of [[rna-base-pairing]] and that a non-zero loop makes the object a **stem-loop**
— the same object detected structurally by [[pre-mirna-hairpin-detection]] and written in
[[rna-dot-bracket-notation]]. This page records what the artifact adds; the model lives on
those concept pages.

## What this file records

- **Online sources:**
  - **IUPACpal** (Alamro et al., *BMC Bioinformatics* 2021; PMC7866733; rank 1) — the
    operative formal definitions: an inverted repeat is *"a single stranded sequence of
    nucleotides with a subsequent downstream sequence consisting of its reverse
    complement"*; the **gapped model `W G W̄ᴿ`** with left arm `W`, spacer/loop `G`
    (`|G| ≥ 0`), right arm = reverse complement of `W`; the **mismatch model** *k*-Hamming
    (`δ_H(W, W̄ᴿ) ≤ k`, perfect = `k = 0`); Watson-Crick complement basis (RNA A⟷U, C⟷G);
    tool parameters minimum/maximum arm length, maximum gap size, maximum mismatches.
  - **Wikipedia "Inverted repeat"** (citing Ussery, Wassenaar & Borini 2008; rank 4) — the
    same definition and the worked example `5'---TTACGnnnnnnCGTAA---3'` (right arm `CGTAA`
    = reverse complement of left arm `TTACG`); **zero-gap ⇒ palindrome** (`5'TTACGCGTAA3'`
    equals its own reverse complement).
  - **EMBOSS `einverted` manual** (rank 3, reference tool) — confirms **inverted repeat =
    stem-loop**: it finds "regions of local alignment of the input sequence and its reverse
    complement that exceed a threshold score"; two arms complementary, intervening region =
    loop/bulge, mismatches/gaps = bulges. Its scored (match +3 / mismatch −4 / gap 12 /
    min-score 50) DP variant is noted but **not** implemented here.
- **Datasets (documented oracles):**
  - *Wikipedia/Ussery example, adapted to RNA* — `UUACGAAAAAACGUAA` (len 16): left arm `UUACG`
    (0–4), 6-nt loop `AAAAAA` (5–10), right arm `CGUAA` (11–15); right arm = revcomp(left)
    (UUACG → complement AAUGC → reverse CGUAA), arm length 5.
  - *Palindromic IR with minimal RNA loop* — `GGCCAAAGGCC` (len 11): left arm `GGCC` (0–3),
    3-nt loop `AAA` (4–6), right arm `GGCC` (7–10); GGCC → CCGG → GGCC.
- **Corner cases / failure modes:**
  - **Antiparallel, not parallel** — the right arm is the *reverse* complement; a sequence
    whose arms match in parallel (complement-only, not reversed) is not an IR.
  - Zero-gap palindrome (`|G| = 0`) is out of scope of the RNA default (a loop is required —
    biologically a hairpin loop needs ≥ 3 unpaired nt).
  - Arm shorter than the minimum length is not reported; every **maximal** stem is reported (a stem is dropped only when contained in both arms of another stem —
    EMBOSS `palindrome` nesting filter), so alternative pairings sharing bases are all kept.
  - N / R / Y / other ambiguity codes never pair (the former strict IUPAC complement made N·N, S·S, W·W and any non-IUPAC character self-pair).
  - Loop length below `minSpacing` / above `maxSpacing` excludes the IR; no `W G W̄ᴿ`
    decomposition ⇒ empty result.

## Deviations and assumptions (revised 2026-09, B12 F22)

The 2026-06 assumptions are **superseded**: the unit is now the RNA entry point of the one stem engine of the repository (`RepeatFinder.FindInvertedRepeats`, REP-INV-001, EMBOSS
`palindrome` model) instead of a private perfect-arms-only search.

1. **Pairing rule = ViennaRNA `CanPair`** (A·U, G·C, G·U wobble; T read as U; N / IUPAC never pair — Varani & McClain 2000 / Crick 1966 for G·U; RNA-PAIR-001); `allowWobble: false`
   restricts to A·U, G·C. Replaces the strict Watson-Crick + IUPAC complement.
2. **Maximal stems with the EMBOSS `palindrome` nesting filter** — a stem is dropped only when contained in both arms of another stem; the greedy longest-first non-overlap reporting is
   removed (`GGGGAAACCCCAAAGGGG`: `{(0,3,7,10,4)}` → `{(0,3,7,10,4),(7,10,14,17,4)}`; `GGGGAAAAUUUU`: `{}` → wobble `{(0,3,8,11,4),(1,4,8,11,4)}`; `NNNNAAANNNN`: N·N pair `{(0,3,7,10,4)}` → `{}`).
3. **Mismatches optional** (`maxMismatches`, IUPACpal *k* with `palindrome -nummismatches` end trimming; interior mismatches only): `GGAGGAAACCACC`, minLength 5: k = 0 → `{}`, k = 1 → `{(0,4,8,12,5)}`.
4. **Gapped / scored (einverted, match +3 / mismatch −4 / gap −12, threshold 50)** is not re-implemented here: `RepeatFinder.FindInvertedRepeatsScored` is the single implementation.
5. **Loop bounds** `minSpacing/maxSpacing` = IUPACpal gap bounds; defaults 3/100 are repository conventions.

Numerical confirmation: an independent Python brute force (every exact stem whose pairs all pair, filtered by arm / loop window, minus nested ones) vs `FindInvertedRepeats` — 8 seeds × 1 500 =
**12 000 cases, 0 mismatches**; wrapper == `RepeatFinder.FindInvertedRepeats` on 600 random ACGT strings × (k 0/1) × (wobble on/off), 0 differences.

Recommended coverage (MUST): a known IR (`UUACGAAAAAACGUAA`) returns arms at the exact
positions with right arm = reverse complement of left (antiparallel); a palindromic IR
`GGCCAAAGGCC` returns left 0–3 / right 7–10 / length 4; a parallel-only sequence is **not**
reported; no IR present → empty. SHOULD: arm below `minLength` excluded, exactly `minLength`
reported; loop outside `[minSpacing, maxSpacing]` excluded. COULD: a perfect arm longer than
`minLength` reported at full length. No source contradictions — IUPACpal, Ussery/Wikipedia,
and EMBOSS einverted agree on the reverse-complement-arms definition.
