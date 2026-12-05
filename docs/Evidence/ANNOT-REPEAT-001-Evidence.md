# Evidence Artifact: ANNOT-REPEAT-001

**Test Unit ID:** ANNOT-REPEAT-001
**Algorithm:** Repetitive Element Detection and Classification (tandem repeats, inverted repeats, repeat-class assignment)
**Date Collected:** 2026-06-13

---

## Online Sources

### Wikipedia — Tandem repeat (citing primary sources Duitama et al. 2014; MeSH; Jorda et al. 2010)

**URL:** https://en.wikipedia.org/wiki/Tandem_repeat
**Accessed:** 2026-06-13 · re-fetched 2026-10-14 (SRC citation audit: see corrections below)
**Authority rank:** 4 (Wikipedia citing primaries)

**Key Extracted Points:**

1. **Definition (verbatim):** "A pattern of one or more nucleotides is repeated and the repetitions are directly adjacent to each other" (example given: ATTCG ATTCG ATTCG). The defining structural feature is a **head-to-tail consecutive arrangement** — repetitions occur immediately adjacent with no intervening sequence.
2. **Microsatellite / STR size:** the repeated unit is short (fewer than 10 nt: "Those with fewer are known as microsatellites or short tandem repeats"); the 1–6 bp STR convention is from Tóth et al. (2000) Genome Res 10:967 (PMC310925), not Wikipedia.
3. **Minisatellite size:** "between 10 and 60 nucleotides are repeated".
4. **Minimum copies:** "A tandem repeat in DNA is two or more contiguous, approximate copies of a pattern of nucleotides" — Benson (1999) NAR 27(2):573 (PMC148217); Wikipedia does not state a minimum.

### Wikipedia — Inverted repeat (citing Ussery et al. 2008; Ye et al. 2014)

**URL:** https://en.wikipedia.org/wiki/Inverted_repeat
**Accessed:** 2026-06-13
**Authority rank:** 4 (Wikipedia citing primaries)

**Key Extracted Points:**

1. **Definition (verbatim):** an inverted repeat is "a single stranded sequence of nucleotides followed downstream by its reverse complement."
2. **Spacer/loop:** "The intervening sequence of nucleotides between the initial sequence and the reverse complement can be any length including zero."
3. **Palindrome relationship:** "When the intervening length is zero, the composite sequence is a palindromic sequence." Example: `5'---TTACGnnnnnnCGTAA---3'`.

### IUPACpal — Hampson et al. (2021), BMC Bioinformatics (PMC7866733)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC7866733/
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points:**

1. **Formal IR definition (verbatim):** "An *inverted repeat* (IR) is a string that can be expressed in the form WW̄ᴿ for some string *W*." Here W is the left arm and W̄ᴿ is the reverse complement of W (the right arm).
2. **Gapped IR:** the string is a gapped inverted repeat when expressible as **WGW̄ᴿ** for strings W and G where |G| ≥ 0 (G is the gap/loop/spacer).
3. **Imperfect IR:** a gapped inverted repeat within k mismatches when expressible as WGW̄ᴿ with Hamming distance δ_H(W, W̄ᴿ) ≤ k. A **perfect** inverted repeat is ungapped (G = ε) with zero mismatches.
4. **Detection parameters:** users specify minimum arm length, maximum arm length, maximum gap, and maximum mismatches.

### RepeatMasker documentation (Smit, Hubley & Green; Repbase library)

**URL:** https://www.repeatmasker.org/webrepeatmaskerhelp.html
**Accessed:** 2026-06-13
**Authority rank:** 3 (established reference tool / curated database)

**Key Extracted Points:**

1. **Repeat classes (output categories):** SINE, LINE, LTR, DNA (DNA transposons), Satellite, Simple_repeat (microsatellites), Low_complexity, Small RNA, and Unclassified/Unknown.
2. **Classification method (verbatim sense):** "Sequence comparisons in RepeatMasker are performed by the program cross_match … Smith-Waterman-Gotoh"; it "lists all best matches (above a set minimum score) between the query sequence and any of the sequences in the repeat database." Classification is by **homology / best match to a known repeat element in the library**, not exact identity.
3. **Database-driven:** the screened repeat databases are based on Repbase Update (G.I.R.I.); the class of the best-matching library entry is assigned to the query.

---

### EMBOSS 6.6.0 palindrome / IUPACpal (opened 2026-11-25, B11 review)

- `palindrome.acd` (local `/usr/share/EMBOSS/acd/palindrome.acd`): `minpallen` default 10, minimum 1; `maxpallen` default 100; `gaplimit` default 100, minimum 0. Binary run locally as the inverted-repeat oracle (`-nummismatches 0 -overlap Y`).
- IUPACpal README (raw.githubusercontent.com/steven31415/IUPACpal, master): `-m` min_len 10, `-M` max_len 100, `-g` max_gap 100, `-x` mismatches 0.
- EMBOSS palindrome pairs N with N (its complement of N is N); `RepeatFinder` follows EMBOSS einverted (ACGT only), so the N-containing cases were checked against an independent brute-force maximal-stem oracle instead.

### Maximal repetitions (Kolpakov & Kucherov 1999) — tandem convention

- Exact tandem repeat of period p = maximal run `S[a..e)` with `S[x] = S[x+p]`; reported at its left end with ⌊(e−a)/p⌋ complete copies and a primitive ACGT unit (MISA `([acgt]{p})\1{k-1,}`, pytrf). Implemented canonically by `RepeatFinder.FindMicrosatellites` (B04). pytrf 1.5.0 (PyPI) `GTRFinder` was run but scans greedily across periods (a run consumed at one period hides an overlapping run of another), so it is not the per-period oracle; an independent Python maximal-run implementation was used.

## Oracle cross-check (B11 review, 2026-11-25)

Harness: C# console calling `GenomeAnnotator` vs Python oracles (scratch, not committed).

| Check | Cases | Elements | Differences |
|---|---|---|---|
| Tandem runs vs independent maximal-run oracle (p 1..60, ACGT primitive, complete copies, span ≥ m) | 1,860 (3 × 600 random/planted incl. N and lowercase, + 60 × 300–1,200 bp with 40–75 bp units) | 6,677 | 0 |
| Inverted stems vs EMBOSS palindrome `-minpallen max(m,2) [F39 2026-12: now `-minpallen m`, minimum 1, 80,052 stems / 0 differences, see B11.md F39] -maxpallen max(100,·) -gaplimit 100 -nummismatches 0 -overlap Y` (ACGT-only cases) | 1,671 | 106,801 | 0 |
| Inverted stems vs brute-force maximal-stem oracle (the 3 × 600 random cases of length ≤ 200 bp, incl. N) | ≤ 1,800 | 98,864 | 0 |
| `ClassifyRepeat` exact (both strands) vs Python | 3 × 1,000 queries | 136 library hits | 0 |
| `ClassifyRepeat` SW-Gotoh vs Biopython 1.88 `PairwiseAligner(local)` (schemes (1,−2,−4,−3)/15, (2,−3,−5,−2)/25, (1,−1,0,−2)/12) | 3 × 1,000 | 926 library hits | 0 |

Old code on the 400-case seed-7 set: tandem 2,187 reported vs 1,446 maximal runs (122 cases differ: rotations, runs of N); inverted 56,759 vs 26,374 EMBOSS stems (sub-stems, N·N pairs, 100-bp truncations, loop cap 50).

## Documented Corner Cases and Failure Modes

### From Wikipedia — Tandem repeat

1. **Single copy is not a repeat:** a motif appearing once (copies = 1) is not a tandem repeat; the minimum is two adjacent copies.
2. **Non-primitive units:** a length-2 unit "AA" is really the mononucleotide A repeated; reporting it as a distinct di-nucleotide repeat double-counts. The primitive (shortest) period should be preferred.

### From IUPACpal (Hampson et al. 2021)

1. **Zero gap = palindrome:** when |G| = 0 the IR coincides with a reverse-complement palindrome (even-length).
2. **Odd-length palindrome:** with a 1-nt loop the centre base is unpaired; arms must still be reverse complements.

### From RepeatMasker

1. **No match above threshold:** if no library entry matches above the minimum score, the query is Unclassified/Unknown rather than forced into a class.

---

## Test Datasets

### Dataset: Tandem repeat worked example (Wikipedia definition)

**Source:** Wikipedia "Tandem repeat" (https://en.wikipedia.org/wiki/Tandem_repeat)

| Parameter | Value |
|-----------|-------|
| Sequence | `ATTCGATTCGATTCG` |
| Repeat unit | `ATTCG` (5 bp) |
| Copies | 3 (head-to-tail) |
| Span | start 0, end 15 (exclusive), length 15 |

### Dataset: Inverted repeat / palindrome (Wikipedia + IUPACpal WW̄ᴿ form)

**Source:** Wikipedia "Inverted repeat"; Hampson et al. (2021) PMC7866733

| Parameter | Value |
|-----------|-------|
| Example (gap 0) | `GAATTC` → arm `GAA`, revcomp arm `TTC`; WW̄ᴿ palindrome |
| Example (gap 6) | `TTACGnnnnnnCGTAA` → left arm `TTACG`, gap `nnnnnn`, right arm `CGTAA` = revcomp(`TTACG`) |
| revcomp(`TTACG`) | `CGTAA` (3'→5' complement reversed) |

### Dataset: Repeat classification by motif size (microsatellite / Simple_repeat)

**Source:** Wikipedia "Tandem repeat"; STR 1–6 bp per Tóth et al. (2000) (PMC310925, not on the Wikipedia page); RepeatMasker classes

| Query motif | Size | RepeatMasker-style class |
|-------------|------|--------------------------|
| `A` | 1 | Simple_repeat (mononucleotide) |
| `CA` | 2 | Simple_repeat (dinucleotide) |
| `CAG` | 3 | Simple_repeat (trinucleotide) |
| 7+ bp tandem | >6 | Satellite / minisatellite (not STR) |

---

## Assumptions

1. **(Superseded 2026-11-25: exact overload now screens both strands; scored Smith-Waterman-Gotoh overload added, B11 F16/F17.) ASSUMPTION: `ClassifyRepeat` library matching is exact-substring containment, not Smith-Waterman homology.** RepeatMasker uses Smith-Waterman-Gotoh against Repbase. A full local-alignment + curated Repbase library is out of scope for one unit; the implemented `ClassifyRepeat(sequence, repeatDb)` screens the query for occurrences of known library elements (a library element exactly contained within the query) and assigns the class of the longest such match, falling back to motif-size simple-repeat classification when no library entry matches. Matching is one-directional (element ⊆ query) so a trivially short query is not forced into a class merely because a longer consensus happens to contain its letters. The repeat-class vocabulary (SINE/LINE/LTR/DNA/Satellite/Simple_repeat/Unknown) is source-backed; only the *matching* relaxation (exact substring vs. scored alignment) is assumed. This is documented as a Framework/Simplified limitation, not an invented constant.

---

## Recommendations for Test Coverage

1. **MUST Test:** tandem repeat `ATTCGATTCGATTCG` is found as unit `ATTCG`, 3 copies, span [0,15) — Evidence: Wikipedia Tandem repeat worked example.
2. **MUST Test:** single occurrence of a motif (copies = 1) is NOT reported as a tandem repeat — Evidence: Benson (1999) NAR 27(2):573 (PMC148217): "two or more contiguous, approximate copies" (not on the Wikipedia page).
3. **MUST Test:** inverted repeat `GAATTC` detected with arms `GAA`/`TTC` (revcomp), gap 0 — Evidence: Wikipedia + IUPACpal WW̄ᴿ.
4. **MUST Test:** gapped inverted repeat `TTACGAAAAAACGTAA` detected: left `TTACG`, right `CGTAA`=revcomp, gap 6 — Evidence: Wikipedia example, IUPACpal WGW̄ᴿ.
5. **MUST Test:** `ClassifyRepeat` returns the library class of an exactly-matching entry (e.g. an `AluY` SINE) — Evidence: RepeatMasker best-match classification.
6. **MUST Test:** `ClassifyRepeat` with no library match falls back to Simple_repeat by motif size / Unknown — Evidence: RepeatMasker Unclassified.
7. **SHOULD Test:** primitive-unit preference — `AAAAAA` reported as mononucleotide `A`, not `AA`/`AAA` — Rationale: avoids double counting (Wikipedia non-primitive corner case).
8. **SHOULD Test:** null / empty / too-short input handling — Rationale: documented input-validation contract; matches sibling analyzer methods.
9. **COULD Test:** O(n²) invariant — every reported tandem repeat's reported `sequence` equals `sequence[start..end]` and is an integer number of unit copies — Rationale: structural invariant of the definition.

---

## References

1. Wikipedia contributors. 2026. *Tandem repeat*. Wikipedia. https://en.wikipedia.org/wiki/Tandem_repeat (cites Duitama J et al. 2014, *Nucleic Acids Res* 42(9):5728–5741, https://doi.org/10.1093/nar/gku212; U.S. NLM MeSH "Tandem Repeat Sequences").
2. Wikipedia contributors. 2026. *Inverted repeat*. Wikipedia. https://en.wikipedia.org/wiki/Inverted_repeat (cites Ussery DW, Wassenaar TM, Borini S. 2008. *Computing for Comparative Microbial Genomics*, Springer; Ye C, Ji G, Liang C. 2014. detectIR. *PLoS ONE* 9(11):e113349, https://doi.org/10.1371/journal.pone.0113349).
3. Hampson SE, Pissis SP, et al. 2021. *IUPACpal: efficient identification of inverted repeats in IUPAC-encoded DNA sequences*. BMC Bioinformatics 22:51. https://doi.org/10.1186/s12859-021-03983-2 (PMC7866733: https://pmc.ncbi.nlm.nih.gov/articles/PMC7866733/).
4. Smit AFA, Hubley R, Green P. *RepeatMasker Open-4*. RepeatMasker documentation. https://www.repeatmasker.org/webrepeatmaskerhelp.html (Repbase Update, G.I.R.I.).
5. Benson G. 1999. Tandem repeats finder: a program to analyze DNA sequences. *Nucleic Acids Res* 27(2):573–580. PMC148217 (abstract re-fetched 2026-10-14 via Europe PMC).
6. Tóth G, Gáspári Z, Jurka J. 2000. Microsatellites in different eukaryotic genomes: survey and analysis. *Genome Res* 10:967–981. PMC310925 (abstract re-fetched 2026-10-14 via Europe PMC: "repeated unit lengths of 1-6 base pairs").

---

## Change History

- **2026-06-13**: Initial documentation.
- **2026-11-25**: B11 review — EMBOSS palindrome / IUPACpal defaults, maximal-run convention, oracle numbers (F14–F17).
