# Antibiotic Resistance Gene Detection

| Field | Value |
|-------|-------|
| Algorithm Group | Metagenomics |
| Test Unit ID | META-RESIST-001 |
| Related Projects | Seqeron.Genomics.Metagenomics |
| Implementation Status | Implemented (databases caller-supplied) |
| Last Reviewed | 2026-12-25 |

## 1. Overview

Two published detection methods over caller-supplied databases:

1. **ResFinder** acquired-gene search of nucleotide contigs [1][2] — `FindAntibioticResistanceGenes`.
2. **CARD RGI protein homolog model** on protein sequences [6] — `FindResistanceGenesByProteinHomology`.

3. **AMRFinderPlus** classification of proteins and contigs (§2.5) — `FindAmrElements` / `ClassifyAmrHits`.
4. **CARD RGI on contigs** (§2.6): Prodigal ORF calling, protein models, nudges — `FindResistanceGenesInContigs`.

`FindResistanceGenes` is the exact-marker special case of (1): identity 1, coverage 1, the whole motif as seed.
Curated databases (ResFinder, CARD, AMRFinderPlus) are not bundled.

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
  the whole Loose set is returned. RGI's Strict-to-Perfect nudge applies to contig input only (§2.6).

### 2.4 PointFinder (chromosomal point mutations)

ResFinder 4.7.3 `cge/pointfinder.py` with the phenotype layer (`cge/phenotype2genotype`, `cge/output`), over one species
directory of the PointFinder database (`genes.txt`, `phenotypes.txt` or the legacy `resistens-overview.txt`, `<gene>.fsa`,
`RNA_genes.txt`) and ResFinder's `antibiotic_classes.txt`.

- **Search** — every gene of `genes.txt` through the `Blaster` selection of §2.1 (`cut_off=False`, minimum coverage 1 %,
  no overlap allowed, `-perc_identity` = identity threshold). `find_best_seqs` joins the hits of a gene (the alignments
  are concatenated over the reference, overlaps removed); the gene counts when its coverage reaches the threshold
  (`-l_p`, default 0.60; `-t_p` default 0.80). Genes named `x-promoter-size-Nbp` are reported as `x-promoter`, after
  the other genes.
- **Comparison** — RNA genes and the promoter part of a promoter gene: nucleotide by nucleotide (`r.2058A>G`,
  `n.-42C>T`, `r.150delA`, insertions); coding regions codon by codon with the standard code (`p.S83L`). Indels are
  named as ResFinder names them (`p.I19_I19delinsIA`, `p.H22del`, `- Frameshift`, `- Frame restored`); the first
  premature stop codon ends the comparison unless `--ignore_stop_codons`; `--ignore_indels` skips indels.
- **Known mutations** — the table row is found by gene, type (sub / ins / del), position and residue; a deletion matches
  when its nucleotides contain a listed deletion of the same reading frame. A "stop codon" section lists the drugs of
  premature stops. A required mutation (`Required mutation` column) must have been seen among the variations of the
  genes searched before it.
- **Reports** — `PointFinder_results.txt` (known mutations), `PointFinder_table.txt` (per gene, with `-u` the
  unknown-mutation report) and the phenotype per antibiotic (`amr_resistant`).

### 2.5 AMRFinderPlus (without `--organism`)

NCBI AMRFinderPlus 4.2.22 (`amrfinder.cpp`, `amr_report.cpp`, `seq.cpp`) [9].

- **Searches** — `blastp -task blastp-fast` (proteins against `AMRProt.fa`) and `tblastn -task tblastn-fast -window_size 15
  -threshold 100` (reference proteins against the contigs, genetic code 11), both `-word_size 5 -evalue 1e-10 -dbsize 10000
  -comp_based_stats 0 -seg no`; `hmmsearch --cut_tc -Z 10000` of `AMR.LIB` against the proteins.
- **Curated BLAST rules** — each hit starts at its family node in `fam.tsv` and takes the first node on the way to the root
  whose rule it passes: identity >= the node's complete or partial identity (default 0.9), reference coverage >= 0.9
  (complete) or `--coverage_min` 0.5 (partial; a shorter hit than 35 aa is dropped unless truncated by a contig end).
  `--ident_min` replaces every curated identity.
- **Method** — ALLELE, EXACT, BLAST, PARTIAL, PARTIAL_CONTIG_END (suffix P protein, X translated), INTERNAL_STOP,
  FRAMESHIFT (HSPs of one reference merged as `Hsp::Merge`), HMM.
- **HMM** — a hit is kept when the printed sequence and best-domain scores reach `hmm_tc1` / `hmm_tc2`; a protein BLAST hit
  below 98 % identity needs the HMM of its family; an HMM of a more specific family overrides BLAST.
- **Selection** — best hit per target and locus (protein and translated hits of one annotated gene compete), fusion
  proteins joined (`::`), symbol, class, subclass and name from the matched node; core elements only unless `--plus`.

### 2.6 RGI contig input (`rgi main -t contig`)

Port of RGI 6.0.8 (`app/ORF.py`, `RGI.py`, `Filter.py`, `Base.py`).

- **ORF calling** (Prodigal 2.6.3, RGI's default): `-m -n -p single` when every contig has at least 20 000 nt and
  `--low_quality` is off — one model trained on all contigs with the motif (non-Shine-Dalgarno) start trainer; else
  `-m -p meta`. Runs of at least 50 N followed by another base are masked; genes may run off contig ends (partial).
  U is passed as an unknown symbol.
- **Protein models** get each ORF protein with the stop `*` Prodigal writes, as `blastp` receives it (the `*` is part of
  the query composition and length, so E-values depend on it).
- **Strict-to-Perfect nudge** (homolog hits, identity 100 % after rounding to two decimals; with or without
  `--include_nudge`): an ORF shorter than, and contained in, the reference is extended upstream by the missing codons
  (first added L, M, I or V read as M); an ORF longer than a reference it contains is trimmed to the reference length
  when the reference CDS is complete. A hit whose extended / trimmed translation equals the reference becomes Perfect.
- **rRNA models** run on the contigs (§2.3). When no ORF is found on any contig RGI reports nothing, rRNA hits included.
- AMRFinderPlus predicts no genes: `-n` alone is a translated search, `-n -p -g` takes the caller's annotation
  (§2.5), so no ORF calling applies to it.

## 3. Contract

| Method | Inputs | Output |
|--------|--------|--------|
| `FindAntibioticResistanceGenes` | contigs, reference genes, identity 0.90, coverage 0.60, wordSize 28, allowedOverlap 30 | `ResistanceHit` (identity, coverage, 1-based contig/reference coordinates, strand, gaps, split flag) |
| `FindResistanceGenesByProteinHomology` | proteins, `ResistanceModel`s, includeLoose false, maxEValue 10 | `RgiHit` per HSP (category, bit score, E-value, identity, coverage, 1-based query/model coordinates) |
| `FindResistanceGenesByProteinModels` | proteins, `RgiModel`s (homolog, variant, overexpression), includeLoose, includeNudge | `RgiModelHit` (category, nudged, mutation, bit score, E-value, coordinates) |
| `FindResistanceGenesByRrnaModels` | contigs, rRNA `RgiModel`s, includeLoose, includeNudge | `RgiModelHit` per HSP and SNP (contig and gene coordinates, strand) |
| `FindResistanceGenesInContigs` | contigs (IUPAC), `RgiModel`s of any type, `RgiContigOptions` (LowQuality, IncludeLoose, IncludeNudge, MaxEValue 10, MetagenomicModels) | `RgiContigAnalysis`: mode, ORFs, `RgiContigHit` (protein hit, ORF, contig coordinates, nudge columns), rRNA hits |
| `FindPointMutations` | contigs, `PointFinderDatabase` (`Parse` of the species files), identity 0.80, coverage 0.60, unknown / ignore-indels / ignore-stops switches, genes | `PointFinderResult`: regions (identity, coverage, coordinates), variants (name, type, position, codons, amino acids, known), phenotype per antibiotic, ResFinder's two text reports |
| `FindAmrElements` | `AmrFinderDatabase` (`Parse` of fam.tsv, AMRProt.fa, AMR.LIB), proteins and/or contigs, annotation (required for both), `AmrFinderOptions` (Plus false, MinIdentity null, MinPartialCoverage 0.5, ReportAllEqual false, TranslationTable 11) | `AmrFinderHit` rows in `amrfinder` order; `ToAmrFinderTsv` |
| `ClassifyAmrHits` | database, `AmrAlignment` HSPs of blastp / tblastn, `AmrHmmHit` rows, options, annotation, contig lengths | the same rows from precomputed searches (`amr_report`) |
| `FindResistanceGenes` | genes, motif → (name, class) | (gene, name, class, identity = 1) per motif that occurs exactly |

Null arguments → `ArgumentNullException`; thresholds outside [0, 1], `wordSize` < 1, `allowedOverlap` < 0,
`maxEValue` ≤ 0 → `ArgumentOutOfRangeException`. Sequences are compared case-insensitively; U is read as T; in the
nucleotide search identities are equal codes (as BLAST+; IUPAC scoring as BLAST). References shorter than `wordSize` cannot be hit.

## 4. Algorithm

Nucleotide: `BlastNucleotideSearch` (`Seqeron.Genomics.Alignment`), the `blastn` megablast pipeline with the
reference genes as subject database and each contig (both strands) as query: exact word hits met in the BLAST+
subject-scan order, including the BLAST+ mini-extension on the 2-bit packed query, word verification and the packing of
subject ambiguity codes into pseudo-random bases (`CRandom` seeded with the subject length); one-hit ungapped extension
(X-drop equal to the ungapped cut-off score); greedy gapped extension [4] with preliminary X-drop 25 bits and
final X-drop 100 bits; containment, common-endpoint and ambiguity re-evaluation steps; percent-identity filter;
Karlin-Altschul E-value ≤ 10 over the effective search space of the whole gene database (NCBI `algo/blast/core`:
`na_ungapped.c`, `greedy_align.c`, `blast_gapalign.c`, `blast_traceback.c`, `blast_hits.c`, `blast_itree.c`). A contig
therefore yields the HSPs `blastn` reports, e.g. two pieces for a gene interrupted by a long insertion. Then the
`Blaster` selection of §2.1, including its hit key `contig:qstart..qend:gene:score` (HSPs sharing it are one entry, the
later one replacing the earlier).

AMRFinderPlus: `BlastProteinSearch` with word size 5 (compressed 15-letter alphabet) and `-dbsize`,
`BlastTranslatedSearch` (six frames, sum statistics) and `Plan7ProfileHmm.HmmSearch` with trusted cut-offs; then the ports of
`Hsp`, `Hsp::Merge` and `amr_report`.

`FindResistanceGenes` is a plain exact containment test on both strands (no seeding or E-value).

Protein: `BlastProteinSearch` with the `blastp` defaults (composition-based statistics mode 2, no SEG) against the
model database; every HSP of every model is classified.

Complexity: the `blastn` / `blastp` heuristics (indexing linear in database length; extension cost grows with the
number of word hits).

## 5. Implementation Notes

Location: `src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.Resistance.cs` (ResFinder, markers, homolog entry point),
`MetagenomicsAnalyzer.Rgi.cs` (RGI models), `MetagenomicsAnalyzer.RgiContigs.cs` (contig input; ORFs from `GenomeAnnotator`'s Prodigal port) and `MetagenomicsAnalyzer.PointFinder*.cs` (PointFinder: database parser, mismatch caller,
search and reports), `MetagenomicsAnalyzer.Amr*.cs` (AMRFinderPlus; searches in `BlastProteinSearch`,
`BlastTranslatedSearch` of `Seqeron.Genomics.Alignment`). PointFinder reuses the ResFinder search (`BlasterHsps`, `ResFinderSelection`), not a second aligner.
The repository suffix tree is not used: seeds are fixed-length words of many references (hash lookup).

### 5.3 Conformance

Oracle `tools/review/oracles/B17/resistance_oracle.py` (cgecore 2.0.1 `Blaster`, BLAST+ 2.12.0): 3400 / 3400 random
cases identical in every hit (contig/reference coordinates, identity, coverage; 7706 hits). The alignment search alone,
`blastn_oracle.py` (all HSPs, scores, coordinates, identities, gaps, bit scores, E-values) against BLAST+ 2.12.0: every
random case identical, including tandem repeats and ambiguity codes in the query (9000 cases), no repeats (6000), word
sizes 4-48 with many ambiguity codes and long queries (3000) and IUPAC codes / N runs in the subjects (6000). RGI rules over default `blastp`: 800 / 800 random cases identical (3635
HSPs: model, category, bit score, coordinates). Variant, overexpression, rRNA and nudge:
`rgi_models_oracle.py` runs RGI 6.0.8's own model classes on generated `card.json` fragments (hit set, category,
nudge, SNP and query SNP, coordinates, scores).

PointFinder: `tools/review/oracles/B17/pointfinder_oracle.py` runs the unmodified ResFinder 4.7.3 command line (PyPI
`resfinder`, cgecore 2.0.1, BLAST+ 2.12.0, pointfinder_db 4.2.0) on random mutated contigs of every kind of gene
(listed and random substitutions, in-frame and frameshifting indels, premature stops, RNA genes, promoters, split and
truncated genes, reverse strand, `-u`, `--ignore_indels`, `--ignore_stop_codons`, `-g`, legacy `resistens-overview.txt`) and
compares genes found (coordinates, identity, coverage), variations, resistant antibiotics (class, variations),
`PointFinder_results.txt` and `PointFinder_table.txt`: 1410 random cases of the current table format and 250 of the legacy format, 0 differ (about 23 000 variations). `pointfinder_fixture.py` prints the values locked in the unit
tests.

AMRFinderPlus: `tools/review/oracles/B17/amrfinder_oracle.py` runs the unmodified `amrfinder` 4.2.22 (database
2026-10-29.1, BLAST+ 2.17.0, HMMER 3.4) on random proteins and contigs derived from the reference proteins
(substitutions, truncations, indels, internal stops, fusions, frameshifts, contig ends, N runs) and compares the whole
report, both for the classification of the BLAST+ / HMMER output (`files`) and for the library's own searches
(`search`). BLAST+ 2.12.0 is not a usable reference for `tblastn -word_size 5 -threshold 100`: its compressed-alphabet
lookup loses exact words (two residues of one group no longer match), which 2.17.0 does not. `amrfinder_fixture.py` builds the unit-test fixture and records its reports.

RGI contig input: `tools/review/oracles/B17/rgi_contig_oracle.py` runs the unmodified `RGI` class (commit c3b6446,
Prodigal 2.6.3, BLAST+ 2.12.0) on contigs cut from random genomes with N runs and ambiguity codes; `prodigal_oracle.py`
compares the gene calls with the Prodigal binary; `rgi_contig_fixture.py` builds the unit-test fixture.
`blastp_composition_oracle.py` checks queries with B, Z, X and `*` (3040 HSPs, 0 differ).

### 5.4 Deviations

| # | Item | Effect |
|---|------|--------|
| 1 | BLASTP only (protein) | RGI can also run DIAMOND (`-a DIAMOND`), whose bit scores differ slightly from BLASTP |
| 2 | PointFinder `-g` | ResFinder 4.7.3 writes the two text files, then stops with `KeyError: 'excluded'` (no JSON, no phenotypes); the full result is returned and the text equals ResFinder's |
| 4 | AMRFinderPlus without `--organism` | point mutations, susceptibility alleles, `POINT_DISRUPT` and organism-specific suppression are not reported; GFF files are not parsed (loci are given as objects) |
| 5 | RGI contig input, metagenomic mode | the library's own pre-trained models instead of Prodigal's 50 GPL-3.0 models, unless the caller passes them (`MetagenomicModels`); with Prodigal's models the output equals RGI's |
| 6 | RGI contig input | Prodigal's truncation of training input beyond 32 Mb is not reproduced; DIAMOND and pyrodigal ORF finder options of RGI are not provided |
| 3 | PointFinder defects of ResFinder 4.7.3 (kept by default, `CorrectReferenceDefects` removes them) | the drug string of a "stop codon" section and every drug / PMID of a legacy table is joined character by character (`R, i, f, a, ...`); a required mutation counts only when it lies in a gene searched earlier; `-g` drops the "excluded" section |

## 6. Limitations

Databases and cut-offs are caller-supplied. Not covered: PointFinder on sequencing reads (KMA mapping) and ResFinder's HTML /
JSON file layout (the results are returned as objects and as the two text reports), RGI's protein
knock-out / efflux meta-models, read-based (KMA) ResFinder, AMRFinderPlus `--organism` analyses (point mutations).

## 7. Example

```csharp
var hits = MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contigs, resFinderGenes).ToList();
```

Tests: `MetagenomicsAnalyzer_FindAntibioticResistanceGenes_Tests`, `MetagenomicsAnalyzer_RgiModels_Tests`, `MetagenomicsAnalyzer_PointFinder_Tests`, `MetagenomicsAnalyzer_AmrFinder_Tests`. Evidence:
[META-RESIST-001-Evidence.md](../../../docs/Evidence/META-RESIST-001-Evidence.md).

## 8. References

1. Zankari E, Hasman H, Cosentino S, et al. 2012. Identification of acquired antimicrobial resistance genes. J Antimicrob Chemother 67(11):2640–2644. https://academic.oup.com/jac/article/67/11/2640/707208
2. ResFinder 4.7.3 (PyPI `resfinder`: `run_resfinder.py`, `cge/config.py`) and `cgecore` 2.0.1 `blaster/blaster.py`.
3. Pipeline validation for AMR genes in carbapenem-resistant K. pneumoniae (2023). Sci Rep 13. https://www.nature.com/articles/s41598-023-42154-6
4. Zhang Z, Schwartz S, Wagner L, Miller W. 2000. A greedy algorithm for aligning DNA sequences. J Comput Biol 7:203–214.
5. Alcock BP, et al. 2023. CARD 2023. Nucleic Acids Res 51:D690–D699; McArthur AG, et al. 2013. Antimicrob Agents Chemother 57:3348–3357.
6. arpcard/rgi `app/HomologModel.py`, `app/Base.py`, `app/MainBase.py`. https://github.com/arpcard/rgi
7. Zankari E, Allesøe R, Joensen KG, Cavaco LM, Lund O, Aarestrup FM. 2017. PointFinder: a novel web tool for WGS-based detection of antimicrobial resistance associated with chromosomal point mutations in bacterial pathogens. J Antimicrob Chemother 72(10):2764–2768.
8. Bortolaia V, et al. 2020. ResFinder 4.0 for predictions of phenotypes from genotypes. J Antimicrob Chemother 75(12):3491–3500; PointFinder database (bitbucket.org/genomicepidemiology/pointfinder_db, 4.2.0).
9. ncbi/amr, tag `amrfinder_v4.2.22` (`amrfinder.cpp`, `amr_report.cpp`, `seq.cpp`, `seq.hpp`, `fasta_check.cpp`); AMRFinderPlus database 2026-10-29.1; Feldgarden M, et al. 2021. AMRFinderPlus and the Reference Gene Catalog. Sci Rep 11:12728.
