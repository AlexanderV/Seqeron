# PROSITE Pattern Matching

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinMotif |
| Test Unit ID | PROTMOTIF-PROSITE-001 |
| Related Projects | Seqeron.Genomics |
| Implementation Status | Complete (pattern syntax, ps_scan matching semantics, generalized profiles) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

PROSITE pattern matching in this repository converts PROSITE pattern syntax into .NET regular expressions and then searches protein sequences with the converted regex. The focus is the formal PROSITE pattern language itself, including anchors, exclusions, repetitions, and the rare `[G>]` C-terminal bracket form documented by PROSITE. Matching is deterministic and case-insensitive and reproduces the PROSITE reference scanner `ps_scan.pl` (ScanProsite): the tokenizing grammar of `prositeToRegexp` (including the extended-syntax Kleene star `*` and IUBMB `B`/`Z` ambiguity handling) and the default greedy / overlap / no-include scan of `scanPattern`. A caller-supplied `prosite.dat` can be scanned as a whole (§4.4). The profile entries (`MATRIX`) of that file are searched with the generalized-profile alignment of `pfscan` (§4.5).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

PROSITE defines a formal pattern notation for biologically meaningful protein sequence motifs and describes that notation in the PA-line specification of the PROSITE User Manual. A PROSITE pattern is a declarative description of accepted residues, exclusions, anchors, and repeat counts, and pattern matching asks whether a sequence contains a subsequence satisfying that specification (PROSITE User Manual; Hulo et al., 2007).

### 2.2 Core Model

The core model has two stages. First, parse the PROSITE pattern from left to right and replace each syntax element with an equivalent regular-expression construct. Second, search the protein sequence for every occurrence of the converted regex. The current source and tests cover the standard PROSITE elements `x`, `[ABC]`, `{ABC}`, repetition markers, terminus anchors, and the rare `[G>]` bracket form noted in PROSITE examples such as PS00267 and PS00539 (PROSITE User Manual; ScanProsite documentation).

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Literal residues, wildcards, character classes, exclusions, repetitions, and terminus anchors preserve their declared PROSITE meaning after conversion. | The converter maps each syntax element to a corresponding regex construct. |
| INV-02 | A period terminates the PROSITE pattern. | The PROSITE PA-line specification treats `.` as the end of the pattern. |
| INV-03 | `[G>]` denotes either a literal `G` or the end of the sequence. | The PROSITE User Manual defines `>` inside the bracketed final element as a C-terminal alternative. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `prositePattern` | `string` | required | PROSITE-format pattern string | Null or empty input converts to the empty regex string |
| `proteinSequence` | `string` | required for `FindMotifByProsite(...)` | Protein sequence searched with the converted regex | Null or empty input yields no matches |
| `motifName` | `string` | `Custom` | Name stored in each returned `MotifMatch` | Caller-supplied label |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `ConvertPrositeToRegex(...)` | `string` | Converted .NET regex string |
| `Start` | `int` | Inclusive 0-based start index of a PROSITE match |
| `End` | `int` | Inclusive 0-based end index of a PROSITE match |
| `Sequence` | `string` | Uppercased matched substring |
| `MotifName` | `string` | Caller-supplied motif label |
| `Pattern` | `string` | Original PROSITE pattern string |
| `Score` | `double` | Information content of the hit in bits (Pattern_Matching_Methods.md §2.2) |
| `EValue` | `double` | Expected number of random occurrences: (N − L + 1)·Π P(position), P = summed Swiss-Prot frequency of the accepted residues; one position for a terminus-anchored hit (Pattern_Matching_Methods.md §2.2) |

### 3.3 Preconditions and Validation

`ConvertPrositeToRegex(...)` returns the empty string for null or empty input. `FindMotifByProsite(...)` returns no matches for null or empty sequence or pattern input. Matching is case-insensitive because the repository uppercases the sequence before scanning. Coordinates are inclusive 0-based indexes. Both methods throw `FormatException` for a pattern that is not valid PROSITE syntax (unbalanced or empty brackets, a repeat without an element, a non-numeric or descending repeat count, a stray `*`, `?` or `+`).

## 4. Algorithm

### 4.1 High-Level Steps

1. Read the PROSITE pattern from left to right.
2. Translate each syntax element into its regex equivalent, dropping separators and stopping at the first terminating period.
3. Pass the converted regex to `FindMotifByPattern(...)` together with the input sequence and motif name.
4. Return every captured match span from the delegated regex scan.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

| Syntax Element | Meaning | Regex Equivalent |
|---------------|---------|------------------|
| `A` | Specific amino acid | `A` |
| `x` | Any amino acid | `.` |
| `[ABC]` | Any of the listed residues | `[ABC]` |
| `{ABC}` | Any amino acid except the listed residues | `[^ABC]` |
| `-` | Element separator | dropped |
| `(n)` | Repeat the preceding element `n` times | `{n}` |
| `x(n,m)` | Wildcard repeated from `n` to `m` positions | `.{n,m}` |
| `<` | N-terminus anchor | `^` |
| `>` | C-terminus anchor | `$` |
| `.` | Pattern terminator | parsing stops |
| `[G>]` | `G` or end-of-sequence in the final element | `(?:G|$)` |
| `e*` | Element repeated zero or more times (ScanProsite extended syntax, e.g. `<{C}*>`) | `e*` |
| `X` / class containing `x` | Any residue (ps_scan: `$state =~ /x/i`) | `.` |

**Ambiguity mode** (`ConvertPrositeToRegex(p, true)`, used by `FindMotifByProsite`; ps_scan `prositeToRegexp`): pattern `B` → `[NDB]`, `Z` → `[QEZ]`; an accepted set containing N or D also accepts `B`, one containing Q or E also accepts `Z` (`N` → `[NB]`, `[DE]` → `[DEBZ]`); an exclusion of `B`/`Z` excludes `NDB`/`QEZ`. A sequence `X` is accepted only by `x` and `{...}` positions (ps_scan user-pattern mode, effective `max_x = 0`). Source: ps_scan README "The ps_scan program will produce a match if the sequence has a 'B' and the pattern allows either a 'D' or a 'N', or both (and similarly for Z)."

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `ConvertPrositeToRegex(...)` | `O(p)` | `O(p)` | `p` = PROSITE pattern length; the parser is a single left-to-right pass |
| `FindMotifByProsite(...)` | `O(p + scan)` | `O(k)` | `k` = number of matches; after `O(p)` conversion, matching is delegated to the regex search helper |

### 4.4 Scan against a PROSITE data file

`ReadPrositeEntries(reader)` reads the entries of a `prosite.dat` text and `FindPrositeEntryMatches(protein, entries, options)`
scans the protein with each pattern entry in file order, as `ps_scan.pl -r -d prosite.dat` does.

| Line | Field | Rule (ps_scan `parseProsite`) |
|------|-------|-------------------------------|
| `ID   name; TYPE.` | `Id`, `Type` | `PATTERN`, `MATRIX` (profile), other |
| `AC   PSnnnnn;` | `Accession` | |
| `DE` | `Description` | lines joined with a space |
| `PA` | `Pattern` | lines joined, final period removed |
| `CC   /SKIP-FLAG=TRUE;` | `SkipFlag` | frequent, unspecific motif |
| `CC   /TAXO-RANGE=…;` | `TaxonomicRange` | information only: ps_scan does not filter by it, and release 2026_04 has no such line |
| `DO   PDOCnnnnn;` | `Documentation` | |
| `MA` | `Matrix` | profile text (§4.5) |
| `PP` | `PostProcessing` | rules between profile hits (§4.5) |
| `//` | end of entry | |

| Option | ps_scan | Default |
|--------|---------|---------|
| `SkipFrequentMotifs` | `-s`; also removes a flagged entry that is named in `Accessions` | off |
| `Accessions` | `-p PSnnnnn`; unknown accessions and accessions of the other entry type are errors | all entries of the type |
| `NonGreedy`, `NoOverlaps`, `AllowIncludes` | `-g`, `-v`, `-i` | off |
| `MaxUnknownResidues` | `-x`; `null` = option not given | `null` |
| `Evaluator`, `EvaluatorLevel` | `-b evaluator.dat`, `-l` (mini-profile matches) | off, 0 |
| `PostProcessingAccessions` | `-f PSnnnnn` | none |

**Evaluation of pattern hits (`-b`).** `PrositeEvaluator.Load(reader)` reads `evaluator.dat` (miniprofiles MPnnnnn, same
source and licence as `prosite.dat`). A hit of a pattern PSnnnnn without `SKIP-FLAG` gets `MotifMatch.LevelTag` `(0)` when one
match of MPnnnnn at level −1 or higher (or at level `-l`) covers the whole hit, else `(-1)`; patterns without a mini-profile
get no tag. No hit is removed. This is ps_scan 1.93 [11]; 1.91 stopped at the first profile match behind the hit.

**`-f`.** The named entries and everything linked to them by `PP` lines (either direction, transitively:
`FindPrositePostProcessingGroup`) are scanned; only the named entries (and `-p` ones) are reported. This is what the ps_scan
help says. ps_scan 1.93 as released finds no link (its two expressions expect one blank after `AC`/`PP`, the file has
three), so its `-f` acts like `-p`.

`null` and 0 differ for `MaxUnknownResidues`. Without `-x`, ps_scan adds `X` to every accepted residue set and then drops the hits
that used one; with `-x 0` it does not add it. `A-C(1,3)` on `ACX` gives no hit without `-x` and `AC` with `-x 0`.

The PROSITE data file is not part of this repository (CC BY-NC-ND 4.0); it is at https://ftp.expasy.org/databases/prosite/prosite.dat.

### 4.5 Generalized profiles

`PrositeProfile.Parse(matrix)` reads the `MA` lines (Bucher's syntax, version 1.3 [8]). `FindMatches` and `FindBestMatch` align the
profile to a sequence as `pfscan` does; `FindPrositeProfileMatches(protein, entries, options)` scans all profile entries of a data
file and then applies the level rules of `ps_scan.pl`.

**Model.** A profile of length *L* has match positions 1…*L* (score per residue, score `D` of a deletion) and insert positions
0…*L* between them (score per inserted residue, the 16 transitions between the states B, M, I, D, E, and the initiation and
termination scores `B0/B1`, `E0/E1` for alignments that start or end at a sequence end or inside). The score of an alignment is
the sum along its path.

**Search** (the strategy of `pfsearch` / `pfscan` 2.3, `xali1.f`, `xalip.f`, `xalit.f`), O(*n*·*L*) per pass.

1. A score-only pass finds the best alignment score; nothing is reported when it is below the cut-off.
2. The sequence is then read from left to right. An alignment must have a residue on the protected area N1–N2. The best
   alignment seen so far is accepted as soon as every path still alive entered the protected area only after its last protected
   residue (or at the sequence end). Its protected residues are barred (`DISJOINT: DEFINITION=PROTECT`) and the pass goes on from
   a checkpoint. The reported set is therefore not always that of "take the global best, bar, repeat". `UNIQUE` and
   `BestOnly` report the best score only.
3. Each accepted alignment is traced back in its window; the order in which equal scores are resolved is that of pftools.
4. A `TOPOLOGY=CIRCULAR` profile continues from position *L* to position 1, so tandem repeats form one match.

**Scores.**

| Item | Rule |
|------|------|
| Raw score | integer sum along the alignment |
| Normalized score | `LINEAR`: R1 + R2·raw; `GLE_ZSCORE`: (raw / (R1·(1 − e^(R2·n − R3))) − R4) / R5, *n* = sequence length [8]; single precision as in pfscan |
| Normalization used | lowest `PRIORITY` among the modes named in the level 0 cut-off |
| Selection | raw ≥ the smallest raw score that reaches N_SCORE, ⌈(N_SCORE − R1)/R2⌉ for `LINEAR`; raw ≥ `SCORE` when there is no normalization or `UseRawScores` is set |
| Level | highest cut-off level whose score is reached; 0 = PROSITE counts the hit, −1 = weak |

The normalized score of a PROSITE profile is a per-residue log expectation value: −log10 of the number of random matches expected
per residue [9].

**Level rules of ps_scan** (`PostProcess`, default on; off = `--nopp`): a repeat profile (level text `R`, `R?` or `RR`) raises its
weak hits when a strong one, or a sufficient sum of weak ones, is present; `PP` lines raise (`PROMOTED_BY`) or lower
(`DEMOTED_BY`, `COMPETES_HIT_WITH`, `COMPETES_SEQ_WITH`) hits when another profile matches. `LevelTag` names the rule.
The rules run within each entry first and then between entries, both times from the last entry of the file to the first.

- `RepeatRulesForAllProfiles` (`-a`, not in the ps_scan help): profiles with level text `!` follow the `RR` rule too, with
  the strong cut-off as the required sum (tags `?R`, `?r`).
- `PP /FTREP: PSnnnnn(maxScore|cutOff|size|gapFactor|filter)` (FTrep, L. Cerutti): each match, extended to the full profile,
  is a pulse (raw/maxScore)·sinc²(2π(x − centre)/length); matches with centres at most gapFactor·size apart form a group;
  a group passes when ∫ Σpulses(x)·Σshifted-pulses(x ± size) dx > cutOff (and the best normalized score reaches `filter`,
  if given). Weak matches of passing groups get level 0 (`PROMOTED_FTREP`), all other weak ones −2 (`DEMOTED_FTREP`).
  Release 2026_04 has no `FTREP` line.
- `PostProcessingAccessions` (`-f`) as in §4.4.

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ProteinMotifFinder.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs), [ProteinMotifFinder.PrositeDatabase.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.PrositeDatabase.cs)

- `ProteinMotifFinder.ConvertPrositeToRegex(string)`: translates PROSITE notation into a .NET regex string (residue letters literal).
- `ProteinMotifFinder.ConvertPrositeToRegex(string, bool matchAmbiguityCodes)`: same grammar; `true` adds the ps_scan B/Z ambiguity alternatives.
- `ProteinMotifFinder.FindMotifByProsite(string, string, string)`: converts in ambiguity mode and scans with the ps_scan defaults; the overload with `PrositeScanOptions` sets `-g`, `-v`, `-i`, `-x`.
- `ProteinMotifFinder.ReadPrositeEntries(TextReader)`, `.SelectPrositePatterns(...)`, `.FindPrositeEntryMatches(...)`: PROSITE data file (§4.4).
- `PrositeProfile.Parse(string)`, `.FindMatches(...)`, `.FindBestMatch(...)`; `ProteinMotifFinder.LoadPrositeProfiles(...)`, `.FindPrositeProfileMatches(...)`: generalized profiles (§4.5).
- `ProteinMotifFinder.FindMotifByPattern(string, string, string, string)`: supplies the overlap-aware regex matcher used by the end-to-end PROSITE helper.

### 5.2 Current Behavior

Repository-specific behavior confirmed by source and tests:

- `ConvertPrositeToRegex(...)` returns `""` for null or empty input.
- The parser drops `-` separators, converts exclusions to negated character classes, emits regex quantifiers for repetitions, and stops processing at the first `.`.
- `ConvertPrositeToRegex(...)` contains explicit handling for `>` inside a bracketed terminal element and emits a non-capturing alternation such as `(?:G|$)` for `[G>]`.
- `FindMotifByProsite(...)` stores the original PROSITE pattern in `MotifMatch.Pattern` and delegates the converted regex to `FindMotifByPattern(...)`.
- End-to-end PROSITE matching follows ps_scan `scanPattern` defaults (greedy, overlaps allowed, included hits suppressed).
- Malformed syntax throws `FormatException` (message prefix `Unsupported PROSITE construct`): `?`, `+`, a repetition or `*` not following an element, double repetition, unterminated or empty `[...]`/`{...}`, non-letter inside brackets, non-numeric repetition. ps_scan reports a parsing error for the first four; for the others it passes the text through into an invalid Perl regex, so rejecting is the stricter equivalent.
- A range on a residue element (`[RK](2,4)`) is accepted as ps_scan does, although the manual declares ranges valid only on `x`.
- Returned coordinates are inclusive 0-based indexes, and matching is case-insensitive after uppercasing the input sequence.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Standard PROSITE letters, wildcard `x`, character classes, exclusion classes, separators, repetitions, and terminus anchors.
- Termination of pattern parsing at the first `.`.
- Rare `[G>]` handling for patterns such as PS00267 and PS00539.

**Intentionally simplified:**

- `ReadPrositeEntries` throws `FormatException` for an entry without `ID`, `AC` or `PA` line and for a truncated file; ps_scan drops such entries silently.
- `Score` and `EValue` are not `ps_scan` output (it prints none for pattern hits); see Pattern_Matching_Methods.md §2.2.
- Conversion targets .NET regex constructs directly; matching was cross-checked hit-for-hit against ps_scan.pl (28 patterns incl. PS00001/4/5/6/7/8/9/16/17/18/28/29/267/539, `*`, B/Z/X, × 70 sequences with B/Z/X: 3388/3388 identical hits).
- ps_scan's `-g`, `-v`, `-i` and `-x` are options (`PrositeScanOptions`); 61 440 / 61 440 option/sequence/pattern combinations identical to `ps_scan.pl` 1.91.
- Data file scan: `prosite.dat` 2026_04 (1311 patterns) on 1206 human sequences (half with B/Z/X substitutions) gives the 49 956 hits of `ps_scan.pl -r -d`, in the same order; also identical with `-s`, `-g`, `-v`, `-i`, `-x 0`, `-x 2`, `-x -1` and `-p` (10 runs).

- Profiles, all 1452 of `prosite.dat` 2026_04 on the same 1206 sequences at level −1: the 9287 matches of `pfsearch` 2.3 with equal raw and normalized scores, levels, positions and alignments. `FindPrositeProfileMatches` on 101 of these sequences: the 803 hits (level −1), 907 (level −1, `--nopp`) and 479 (level 0) of `ps_scan.pl` with equal levels and level tags.
- Profile matches are listed by position, pfscan lists them in the order in which its algorithm completes them.
- Characters that are not letters count as unknown residues, so positions refer to the caller's string; pfscan deletes them.
- Where pfscan reports "Illegal alignment" or a score of −99999 (`-a` on pairs without a possible alignment), `FindBestMatch` returns `null` or the valid low-scoring alignment.
- Random artificial profiles against `pfsearch` (`tools/review/oracles/B14/prosite_profile_pfsearch_random_oracle.py`): no difference in
  any case with a reference result, linear and circular. There is none where `pfsearch` stops with "Illegal alignment found" (no
  residue of the best alignment on a protected position; this library reports that alignment and ends the search), crashes
  (some circular profiles; a consistent traceback is reported) or prints a record at position 0 (`UNIQUE` circular profiles with
  nothing found; nothing is reported). No PROSITE profile permits these.
- ps_scan options `-b`, `-a`, `-f`, `FTREP`: on `prosite.dat` + `evaluator.dat` 2026_04 and the 1206 sequences the 49 956 hits and
  tags of `ps_scan.pl` 1.93 `-r -b` (3254 `(0)`, 117 `(-1)`; also `-l 1`, and `-s -x 1`). `-a` and `-f` are checked on profile
  subsets and synthetic data (14 option sets, `prosite_postprocessing_options_oracle.py`).

**Not implemented:**

- Alternate output conventions such as 1-based coordinates; **users should rely on:** no current alternative in this repository.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty or null pattern | Conversion returns `""`; matching returns no hits | Both entry points guard the empty-pattern case |
| Trailing period | Content after `.` is ignored | The parser stops at the first terminator |
| `[G>]` at the sequence end | Match may end exactly at the sequence boundary | `[G>]` maps to `G` or end-of-sequence |
| `[G>]` in the middle of a sequence without `G` | No match | The `$` branch cannot match mid-sequence |
| Empty protein sequence | Returns no matches | The delegated motif search short-circuits empty input |

### 6.2 Limitations

Nothing is downloaded: the caller supplies the data file. A protein without pattern hits can still contain a PROSITE domain that is described by a profile only.

## 8. References

1. PROSITE User Manual. SIB Swiss Institute of Bioinformatics. https://prosite.expasy.org/prosuser.html
2. ScanProsite Documentation. https://prosite.expasy.org/scanprosite/scanprosite_doc.html
3. Hulo N, Bairoch A, Bulliard V, et al. The 20 years of PROSITE. Nucleic Acids Research. https://doi.org/10.1093/nar/gkm977
4. De Castro E, Sigrist CJA, Gattiker A, et al. ScanProsite. Nucleic Acids Research. https://doi.org/10.1093/nar/gkl124
5. PROSITE PS00267. Tachykinin family signature. https://prosite.expasy.org/PS00267
6. PROSITE PS00539. Pyrokinins signature. https://prosite.expasy.org/PS00539
7. ps_scan.pl 1.91 (`parseProsite`, `processMotif`, `scanPattern`). https://raw.githubusercontent.com/ebi-pf-team/interproscan/master/core/jms-implementation/support-mini-x86-32/bin/prosite/ps_scan.pl
8. Bucher P. A generalised profile syntax for protein and nucleic acid sequence motifs, version 1.3 (1997). `profile.txt` of the pftools package. https://gensoft.pasteur.fr/docs/pftools/3.2.5/doc/profile.txt
9. PROSITE documentation PDOC50099 (normalization of profile scores). https://prosite.expasy.org/PDOC50099
10. pfscan 2.3, pftools 3.2.12 (run as the reference program). https://github.com/sib-swiss/pftools3
11. ps_scan.pl 1.93 (`scanPattern`, `%postProcessDispatchTable`, `FT`/`AC`/`group_matches`, `addPPLinkedMotifs2FetchStruct`), PROSITE `evaluator.dat` 2026_04. https://ftp.expasy.org/databases/prosite/ (opened through the mirror https://bio.nic.funet.fi/pub/mirrors/ftp.expasy.org/databases/prosite/)
