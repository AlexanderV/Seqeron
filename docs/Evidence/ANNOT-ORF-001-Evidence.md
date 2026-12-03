# Evidence Artifact: ANNOT-ORF-001

**Test Unit ID:** ANNOT-ORF-001
**Algorithm:** Open reading frames (`GenomeAnnotator.FindOrfs`, `FindLongestOrfsPerFrame`; engine `Translator.FindOrfs` / `Translator.FindStartToStopOrfs`)
**Date Collected:** 2026-11-25 (review-2026-09 B11, F1-F3) and 2026-12 (audit item A1 / F41; documentation WP R2-5 2026-12-03)

---

## Online sources (what was actually opened)

### EMBOSS getorf (`getorf.c`, `getorf.acd`)
`raw.githubusercontent.com/kimrutherford/EMBOSS` (neutral User-Agent). Specification of the `-find` modes (0 = stop-to-stop translation, 1 = start-to-stop,
`-methionine` default Y: an initiating codon is reported as Met), the per-frame open-region logic (leading segment starts at the frame offset, trailing
segment runs to the last complete codon) and one region per stop-delimited segment. The canonical port lives in `Translator` (B02 F6-F8).

### Prodigal V2.6.3 `sequence.c` `is_start()`
`raw.githubusercontent.com/hyattpd/Prodigal/GoogleImport/sequence.c`: translation table 11 accepts exactly ATG/GTG/TTG as starts. This start set is a
start-selection policy of `GenomeAnnotator`, not a `GeneticCode` table; stop recognition and translation come from `GeneticCode` / `Translator.Translate`.

### Biopython 1.88 `Seq.translate(table, cds=True)`
Initiator codon translated as Met; used (installed locally via pip) as the translation reference of the oracle.

### NCBI ORFfinder option snippets; Rosalind ORF sample
Option semantics (minimal ORF length, start codon sets) and the sample dataset with its expected proteins (the Rosalind page itself is not reachable by
curl; the sample is locked in the tests together with an exact Biopython-derived six-frame set). NCBI C++ Toolkit `orf.cpp` (codons containing N match neither start
nor stop) is cited from the earlier evidence of this unit.

---

## Stage A — definition

Six-frame search, half-open forward-strand coordinates, `minLength` in amino acids, Rosalind semantics (every start paired with its nearest in-frame stop,
nested ORFs sharing a stop all reported) are correct. Initiator translation and the meaning of `requireStartCodon = false` were unspecified; they are now
documented from EMBOSS getorf + Biopython (F1, F2).

## Stage B — implementation vs the validated definition

**F1** alternative initiator (GTG/TTG) translated as Met (`FindOrfs("GTGAAAAAAAAATAA",1,false)` was `VKKK*`, now `MKKK*` = Biopython `translate(table=11, cds=True)`).
**F2** `requireStartCodon=false` reproduces getorf `-find 0` (`"CCCAAATAAGGG"` -> {0,9,PK\*; 1,10,PNK; 2,11,QIR; 9,12,G}).
**F3** no duplicate sub-ORFs in stop-to-stop mode (`"TAAATGAAATAA"` -> {1,7,K\*; 2,11,NEI; 3,12,MK\*; 7,10,N}).
First cross-check: independent Biopython/getorf-semantics reference vs `FindOrfs` on 2,988 random sequences (all modes/strands/minLength): 0 mismatches
(except ambiguous-N codons, a `Translator` behaviour at that time).

## Stage B (F41) — second ORF engine removed, delegation to `Translator`

`GenomeAnnotator.FindOrfs` carried a private engine next to the getorf port (rule 3, no duplication). Now:

| `requireStartCodon` | Delegated call |
|---|---|
| `false` | `Translator.FindOrfs(OrfFindMode.TranslationStopToStop)`, minSize = 3 * max(minLength, 1), maxSize = int.MaxValue (== getorf `-find 0`) |
| `true` | new additive `Translator.FindStartToStopOrfs(sequence, {ATG,GTG,TTG}, reportNestedStarts: true)` (defaults == `-find 1`; terminated ORFs only) |

GenomeAnnotator only maps records (half-open coordinates, reverse strand `L - end`, protein + terminating `*`, ordering strand/frame/start).

**Oracle.** Independent Python reference (getorf semantics + Biopython `translate(table=1)`, initiator -> M) vs the new code on 3,300 random sequences (0-300 nt,
mixed case, codon-biased) x minLength {1,2,3,5,12} x {both strands, forward} x {start-to-stop, stop-to-stop} = **66,000 cases: 0 mismatches**. Differential
old engine (scratch build of HEAD~) vs new on the same set: **0 differences** (byte-identical, incl. the `Sequence` string and case). IUPAC-ambiguous set
(N, R, Y ..., 10,247 cases): identical. RNA: 115 sequences, result with `U` == result with `T`.

**Intended behaviour changes.** (1) A non-IUPAC character (`-`, `*`, digit, space, `X`) now always raises `ArgumentException` (old: only when the bad codon reached
translation / reverse complement). (2) RNA `U` is read as `T` (old: `AUG` was not a start).

**Translation tables (F55).** An internal overload takes a Prodigal translation table (`CodonRules.For`); table 11 is the default and unchanged; tables whose Prodigal
stop set differs from NCBI (TGA stop) are rejected there (use training / DP).

## R4-1 — genetic code and start-codon options (B11)

Public overloads `FindOrfs(..., GeneticCode? geneticCode, IEnumerable<string>? startCodons = null)` / `FindLongestOrfsPerFrame(..., geneticCode, startCodons)`; MCP `translationTable` (optional NCBI id) and `startCodons`. Default (no code, no starts) unchanged: standard code + ATG/GTG/TTG.

**Default-start rule (decision).** Code given and `startCodons` null -> the code's own NCBI start codons. Sources opened: Biopython 1.88 `Bio.Data.CodonTable` (`start_codons`/`stop_codons`/`forward_table`; `Seq.translate(table=N, cds=True)` requires the first codon in the table's start set and translates it as M, e.g. table 1 accepts CTG/TTG/ATG and rejects GTG, table 11 accepts ATT) and EMBOSS getorf 6.6 (installed; `-table N -find 1` takes initiators from the table, `-methionine Y`). No code -> ATG/GTG/TTG (Prodigal `is_start`, F41). Stop-to-stop ignores `startCodons`.

**Oracle 1 (Python/Biopython reference).** 3,300 random sequences (0-300 nt, half codon-biased) x tables {default, 1, 2, 4, 11, 25} (19,800 cases, 216,665 ORFs) with random minLength {0,1,2,5,10}, both/forward strand (80/20), custom start sets (ATG only 20%, `atg/GTG/TTG` 10%): **0 mismatches** (strand, frame, start, end, protein incl. `*`).

**Oracle 2 (EMBOSS getorf 6.6 `-table N -find 1 -minsize`).** 3,000 random sequences x tables {1, 2, 4, 11} (table 25 is not offered by getorf 6.6) on both strands: getorf's ORFs (first start per stop) == outermost ORF per stop of the C# result: **0 mismatches** over 85,970 ORFs.

**Rosalind ORF sample** under tables 1/4/11/25, ATG-only vs ATG/GTG/TTG: ATG-only (std and table 11) = the 4 published proteins (`M`, `MGMTPRLGLESLLE`, `MTPRLGLESLLE`, `MLLGSFRLIPKETLIQVAGSSPCNLS`); table 4 gives 16 ORFs (TGA = Trp), table 11 14, table 1 9 (CTG/TTG starts), table 25 7; all equal to the Python reference.

## Tests

`GenomeAnnotator_ORF_Tests` (incl. `FindOrfs_NonIupacCharacter_ThrowsArgumentException` x4, `FindOrfs_RnaInput_EqualsDnaInput` x2, the exact Rosalind six-frame set,
F1-F3 regressions), `Translator_GetOrfModes_Tests` (`FindStartToStopOrfs` defaults == mode 1, nested starts `MMK`/`MK`, custom start set, ambiguous start codon throws).
The fuzz test that asserted tolerance of arbitrary characters was split into `_IupacAmbiguityCharacters_DoesNotCrash...` and `_NonIupacCharacters_ThrowArgumentException`.

## Files

Implementation `src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/GenomeAnnotator.cs` (`FindOrfs`), `src/Seqeron/Algorithms/Seqeron.Genomics.Core/Translator.cs`
(`FindOrfs`, `FindStartToStopOrfs`); tests `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/GenomeAnnotator_ORF_Tests.cs`,
`tests/Seqeron/Seqeron.Genomics.Tests/Unit/Core/Translator_GetOrfModes_Tests.cs`; algorithm doc `docs/algorithms/Annotation/ORF_Detection.md`.
