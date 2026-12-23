# Antibiotic Resistance Gene Detection

| Field | Value |
|-------|-------|
| Algorithm Group | Metagenomics |
| Test Unit ID | META-RESIST-001 |
| Related Projects | Seqeron.Genomics.Metagenomics |
| Implementation Status | Implemented (databases caller-supplied) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Two published detection methods over caller-supplied databases:

1. **ResFinder** acquired-gene search of nucleotide contigs [1][2] — `FindAntibioticResistanceGenes`.
2. **CARD RGI protein homolog model** on protein sequences [6] — `FindResistanceGenesByProteinHomology`.

`FindResistanceGenes` is the exact-marker special case of (1): identity 1, coverage 1, the whole motif as seed.
Curated databases (ResFinder, CARD) are not bundled.

## 2. Scientific / Formal Basis

### 2.1 ResFinder

ResFinder 4 runs `blastn` (default task megablast: word 28, reward 1, penalty -2, linear gap) with each database
gene against the contigs, `-perc_identity` = identity threshold, and selects hits with `cgecore` `Blaster` [2]:

- identity = identities / HSP length (alignment columns, gaps included);
- coverage = (HSP length − gap columns) / reference length;
- HSPs covering 20 % or less are dropped;
- hits of one contig overlapping by at least `acq_overlap` (30) compete on identity × coverage (identical
  interval: identity; equal values: both kept);
- further pieces of an already hit gene are combined into one coverage (split genes; counts gap columns, so it can
  exceed 1);
- finally coverage ≥ `min_cov` (0.60).

A contig reports one best gene **per locus**, on either strand. Identity default: 0.90 is the web-service operating
point [3]; the ResFinder 4 command line defaults to 0.80 [2]; the 2012 publication used 100 % with 2/5 coverage [1].

### 2.2 RGI protein homolog model

`app/HomologModel.py` / `app/Base.py::results` [6]: **Perfect** — the protein equals the reference, or the alignment
is identical over the whole reference; **Strict** — BLASTP bit score ≥ the model's curated `blastp_bit_score`;
**Loose** — any other reported hit. RGI runs `blastp` with default settings (`app/Blast.py`) and classifies every
HSP; per protein only the best category present is kept (all of its HSPs); Loose only on request
(`--include_loose`).

## 3. Contract

| Method | Inputs | Output |
|--------|--------|--------|
| `FindAntibioticResistanceGenes` | contigs, reference genes, identity 0.90, coverage 0.60, wordSize 28, allowedOverlap 30 | `ResistanceHit` (identity, coverage, 1-based contig/reference coordinates, strand, gaps, split flag) |
| `FindResistanceGenesByProteinHomology` | proteins, `ResistanceModel`s, includeLoose false, maxEValue 10 | `RgiHit` per HSP (category, bit score, E-value, identity, coverage, 1-based query/model coordinates) |
| `FindResistanceGenes` | genes, motif → (name, class) | (gene, name, class, identity = 1) per motif that occurs exactly |

Null arguments → `ArgumentNullException`; thresholds outside [0, 1], `wordSize` < 1, `allowedOverlap` < 0,
`maxEValue` ≤ 0 → `ArgumentOutOfRangeException`. Sequences are compared case-insensitively; U is read as T; in the
nucleotide search every other symbol never matches. References shorter than `wordSize` cannot be hit.

## 4. Algorithm

Nucleotide: reference words of length `wordSize` (both strands) are looked up in the contig; around each uncovered
seed a window is aligned with the canonical Smith-Waterman (`SequenceAligner.LocalAlign`, 2 / −4 / gap −5 =
megablast scores doubled), widening the window while the alignment touches its edge and cutting off a neighbouring
copy that outscores the seeded one. Because megablast reports the longer of equally scoring alignments at the gene's
start, a zero-score gapless extension is added on that side. Then the `Blaster` selection of §2.1.

Protein: `BlastProteinSearch` with the `blastp` defaults (composition-based statistics mode 2, no SEG) against the
model database; every HSP of every model is classified.

Complexity: O(total contig length + Σ seeded windows × reference length); protein: the `blastp` heuristic.

## 5. Implementation Notes

Location: `src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.Resistance.cs`.
The repository suffix tree is not used: seeds are fixed-length words of many references (hash lookup).

### 5.3 Conformance

Oracle `tools/review/oracles/B17/resistance_oracle.py` (cgecore 2.0.1 `Blaster`, BLAST+ 2.12.0): on 1400 random
cases 1382 are identical in every hit (contig/reference coordinates, identity, coverage); the rest differ by
co-optimal gap placement or BLAST's X-drop heuristic. RGI rules over default `blastp`: 800 / 800 random cases
identical (3635 HSPs: model, category, bit score, coordinates).

### 5.4 Deviations

| # | Item | Effect |
|---|------|--------|
| 1 | No X-drop / E-value report cut-off (nucleotide) | An insertion-interrupted gene may be one gapped hit instead of two pieces; a weak alignment near the thresholds may differ by a few columns |
| 2 | BLASTP only (protein) | RGI can also run DIAMOND (`-a DIAMOND`), whose bit scores differ slightly from BLASTP |

## 6. Limitations

Databases and cut-offs are caller-supplied. Not covered: PointFinder / RGI protein-variant, overexpression and rRNA
models (chromosomal mutations), RGI ORF prediction from contigs and `--include_nudge`, read-based (KMA) ResFinder,
AMRFinderPlus curated HMM cut-offs, resistance-phenotype tables.

## 7. Example

```csharp
var hits = MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contigs, resFinderGenes).ToList();
```

Tests: `MetagenomicsAnalyzer_FindAntibioticResistanceGenes_Tests`. Evidence:
[META-RESIST-001-Evidence.md](../../../docs/Evidence/META-RESIST-001-Evidence.md).

## 8. References

1. Zankari E, Hasman H, Cosentino S, et al. 2012. Identification of acquired antimicrobial resistance genes. J Antimicrob Chemother 67(11):2640–2644. https://academic.oup.com/jac/article/67/11/2640/707208
2. ResFinder 4.7.3 (PyPI `resfinder`: `run_resfinder.py`, `cge/config.py`) and `cgecore` 2.0.1 `blaster/blaster.py`.
3. Pipeline validation for AMR genes in carbapenem-resistant K. pneumoniae (2023). Sci Rep 13. https://www.nature.com/articles/s41598-023-42154-6
4. Zhang Z, Schwartz S, Wagner L, Miller W. 2000. A greedy algorithm for aligning DNA sequences. J Comput Biol 7:203–214.
5. Alcock BP, et al. 2023. CARD 2023. Nucleic Acids Res 51:D690–D699; McArthur AG, et al. 2013. Antimicrob Agents Chemother 57:3348–3357.
6. arpcard/rgi `app/HomologModel.py`, `app/Base.py`, `app/MainBase.py`. https://github.com/arpcard/rgi
