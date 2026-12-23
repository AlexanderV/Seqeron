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

### 2.3 RGI variant, overexpression, rRNA models and `--include_nudge`

`app/{VariantModel,OverexpressionModel,RrnaModel,Database,Base}.py` [6]. One `blastp` database holds the homolog,
variant and overexpression models (variant and overexpression models only if they list SNPs); each model type is then
classified on its own.

- **Protein variant** — a SNP (reference residue, 1-based reference position, variant; `Var` = any change) counts when
  its position lies strictly after the first aligned reference residue and the aligned query residue is the variant;
  one hit per HSP and SNP, Strict or Loose by the cut-off; never Perfect. The reported query position is counted from
  the start of the alignment row (RGI's `query_snp`).
- **Protein overexpression** — Strict (bit score ≥ cut-off; one hit per SNP present, else one without), else Loose.
  RGI 6.0.8 never reports Perfect here (it compares the query with an empty string).
- **rRNA gene variant** — the model gene is the `blastn` query (megablast, DUST soft masking, `-perc_identity 95`,
  both strands), the contigs are the database; only HSPs carrying a SNP are hits. RGI keeps one Perfect/Strict/Loose
  list per model over all contigs and stores the list itself under each contig, so which Loose hits appear depends on
  the order of the contigs; this is reproduced (each hit reported once).
- **`--include_nudge`** — when a result has no Perfect or Strict hit, Loose hits with ≥ 95 % identity become Strict and
  the whole Loose set is returned. RGI's contig-only Perfect nudge needs its ORF prediction and does not apply.

## 3. Contract

| Method | Inputs | Output |
|--------|--------|--------|
| `FindAntibioticResistanceGenes` | contigs, reference genes, identity 0.90, coverage 0.60, wordSize 28, allowedOverlap 30 | `ResistanceHit` (identity, coverage, 1-based contig/reference coordinates, strand, gaps, split flag) |
| `FindResistanceGenesByProteinHomology` | proteins, `ResistanceModel`s, includeLoose false, maxEValue 10 | `RgiHit` per HSP (category, bit score, E-value, identity, coverage, 1-based query/model coordinates) |
| `FindResistanceGenesByProteinModels` | proteins, `RgiModel`s (homolog, variant, overexpression), includeLoose, includeNudge | `RgiModelHit` (category, nudged, mutation, bit score, E-value, coordinates) |
| `FindResistanceGenesByRrnaModels` | contigs, rRNA `RgiModel`s, includeLoose, includeNudge | `RgiModelHit` per HSP and SNP (contig and gene coordinates, strand) |
| `FindResistanceGenes` | genes, motif → (name, class) | (gene, name, class, identity = 1) per motif that occurs exactly |

Null arguments → `ArgumentNullException`; thresholds outside [0, 1], `wordSize` < 1, `allowedOverlap` < 0,
`maxEValue` ≤ 0 → `ArgumentOutOfRangeException`. Sequences are compared case-insensitively; U is read as T; in the
nucleotide search an ambiguous base never counts as an identity (IUPAC scoring as BLAST). References shorter than `wordSize` cannot be hit.

## 4. Algorithm

Nucleotide: `BlastNucleotideSearch` (`Seqeron.Genomics.Alignment`), the `blastn` megablast pipeline with the
reference genes as subject database and each contig (both strands) as query: exact word hits met in the BLAST+
subject-scan order; one-hit ungapped X-drop (20 bits); greedy gapped extension [4] with preliminary X-drop 25 bits and
final X-drop 100 bits; containment, common-endpoint and ambiguity re-evaluation steps; percent-identity filter;
Karlin-Altschul E-value ≤ 10 over the effective search space of the whole gene database (NCBI `algo/blast/core`:
`na_ungapped.c`, `greedy_align.c`, `blast_gapalign.c`, `blast_traceback.c`, `blast_hits.c`, `blast_itree.c`). A contig
therefore yields the HSPs `blastn` reports, e.g. two pieces for a gene interrupted by a long insertion. Then the
`Blaster` selection of §2.1, including its hit key `contig:qstart..qend:gene:score` (HSPs sharing it are one entry, the
later one replacing the earlier).

`FindResistanceGenes` is a plain exact containment test on both strands (no seeding or E-value).

Protein: `BlastProteinSearch` with the `blastp` defaults (composition-based statistics mode 2, no SEG) against the
model database; every HSP of every model is classified.

Complexity: the `blastn` / `blastp` heuristics (indexing linear in database length; extension cost grows with the
number of word hits).

## 5. Implementation Notes

Location: `src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.Resistance.cs` (ResFinder, markers, homolog entry point) and
`MetagenomicsAnalyzer.Rgi.cs` (RGI models).
The repository suffix tree is not used: seeds are fixed-length words of many references (hash lookup).

### 5.3 Conformance

Oracle `tools/review/oracles/B17/resistance_oracle.py` (cgecore 2.0.1 `Blaster`, BLAST+ 2.12.0): 3400 / 3400 random
cases identical in every hit (contig/reference coordinates, identity, coverage; 7706 hits). The alignment search alone,
`blastn_oracle.py` (all HSPs, scores, coordinates, identities, gaps, bit scores, E-values): 3000 / 3000 random cases
without tandem repeats or query ambiguity codes identical (8995 HSPs); with 15 % of the cases carrying tandem repeats and
ambiguity codes 2994 / 3000 and 599 / 600. RGI rules over default `blastp`: 800 / 800 random cases identical (3635
HSPs: model, category, bit score, coordinates). Variant, overexpression, rRNA and nudge:
`rgi_models_oracle.py` runs RGI 6.0.8's own model classes on generated `card.json` fragments (hit set, category,
nudge, SNP and query SNP, coordinates, scores).

### 5.4 Deviations

| # | Item | Effect |
|---|------|--------|
| 1 | Tandem repeats (nucleotide) | Among co-optimal or mutually redundant alignments inside a tandem repeat, a few HSPs can differ from `blastn` (gap placement, or which of two equivalent windows is kept) |
| 2 | Ambiguity codes in a contig | BLAST+ packs the query into 2 bits for its exact word extension, so an R/Y/... code there can create or lose a seed depending on its position in the subject; here an ambiguous base never seeds |
| 3 | BLASTP only (protein) | RGI can also run DIAMOND (`-a DIAMOND`), whose bit scores differ slightly from BLASTP |

## 6. Limitations

Databases and cut-offs are caller-supplied. Not covered: PointFinder, RGI ORF prediction from contigs, RGI's protein
knock-out / efflux meta-models, read-based (KMA) ResFinder,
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
