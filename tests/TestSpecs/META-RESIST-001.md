# Test Specification: META-RESIST-001

**Test Unit ID:** META-RESIST-001
**Area:** Metagenomics
**Algorithm:** Antibiotic Resistance Gene Detection (ResFinder acquired-gene search; CARD RGI models; PointFinder point mutations)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-25

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Zankari et al. (2012), JAC 67(11):2640–2644 (ResFinder) | 1 | https://academic.oup.com/jac/article/67/11/2640/707208 | 2026-06-13 |
| 2 | genomicepidemiology/resfinder (reference impl. defaults) | 3 | https://github.com/genomicepidemiology/resfinder | 2026-06-13 |
| 3 | Pipeline validation, Sci Rep (2023) 13 | 1 | https://www.nature.com/articles/s41598-023-42154-6 | 2026-06-13 |
| 4 | Benchmarking AMR-gene ID methods, JAC (2016) 71(9):2484 | 1 | https://academic.oup.com/jac/article/71/9/2484/2238319 | 2026-06-13 |
| 5 | Li H (2018), On the definition of sequence identity | 3 | https://lh3.github.io/2018/11/25/on-the-definition-of-sequence-identity | 2026-06-13 |
| 6 | CARD RGI (McMaster) | 5 | https://card.mcmaster.ca/analyze/rgi | 2026-06-13 |

Reference code (authoritative for the rules below): `cgecore` 2.0.1 `blaster.py`, ResFinder 4.7.3, arpcard/rgi `HomologModel.py`; values from `tools/review/oracles/B17/resistance_oracle.py`. The alignment search is `BlastNucleotideSearch` (NCBI `algo/blast/core`), values from BLAST+ 2.12.0 `blastn` (`blastn_oracle.py`).

---

## 2. Canonical Methods Under Test

| Method | Type |
|--------|------|
| `FindAntibioticResistanceGenes` | ResFinder search |
| `FindResistanceGenesByProteinHomology` | RGI homolog model |
| `FindResistanceGenes` | exact markers (containment on either strand) |
| `BlastNucleotideSearch.Database.Search` | `blastn` megablast alignment search |

## 3. Invariants

| ID | Invariant |
|----|-----------|
| INV-1 | identity in [0, 1]; coverage of an unsplit hit in [0, 1] |
| INV-2 | a hit is reported only if identity and coverage reach the thresholds |
| INV-3 | hits of one contig overlapping by >= allowedOverlap compete on identity x coverage |
| INV-4 | exact full-length match: identity 1, coverage 1, on either strand |
| INV-5 | defaults 0.90 / 0.60 / word 28 / overlap 30 |

## 4. Test Cases

| ID | Case | Expected |
|----|------|----------|
| M1 | two genes on one contig, one reverse strand | both, sourced coordinates |
| M2 | 3-bp deletion | gapped hit, identity = coverage = 0.975 |
| M3 | contig edge 70 % / 50 % | reported / rejected by the 0.60 floor |
| M4 | gene split by an insertion | two pieces, combined coverage 1 |
| M4b | 300-bp insertion in a gene | the two `blastn` X-drop HSPs, one split gene |
| M4c | HSPs sharing the cgecore hit key (repeated segment) | one entry; nothing at coverage 0.6, one hit at 0.5 (`Blaster`) |
| M10 | `blastn` HSPs: mismatches, reverse strand with deletion, insertion split, ambiguous base, E-value / identity cut-offs, repeated segment | score, bit score, E-value, coordinates of `blastn` 2.12.0 |
| M10b | `blastn` word finder: query N before the only long run, low-complexity gap placement, subject ambiguity codes, N against N | hit set, score, identities, gaps of `blastn` 2.12.0 |
| M5 | overlapping alleles | best identity only |
| M6 | identity threshold, lower case | sourced |
| M7 | gene shorter than the word size | no hit; hit with smaller word |
| M8 | RGI Perfect / flanked Perfect / Strict / Loose | default `blastp` bit scores (170.244 / 171.4 / 154.451 / 66.6254) |
| M9 | Loose hidden by default; best category only | RGI `results()` |
| M9b | Two HSPs of one model are both reported (154.836 and 78.9518 bits, coordinates) | RGI `HomologModel.py`, BLAST+ 2.12 |
| S1 | invalid arguments, empty / all-N contig | exceptions / empty |

### 4.x RGI variant, overexpression, rRNA models and nudge (B17 WP18b)

`MetagenomicsAnalyzer_RgiModels_Tests`; expected values from arpcard/rgi 6.0.8 model classes + BLAST+ 2.12.0.

| ID | Case | Expected |
|----|------|----------|
| RGI-M1 | Reference / H20I / 3-substitution proteins against variant, overexpression, homolog models | variant only with the SNP; overexpression Strict (never Perfect); homolog Perfect |
| RGI-M2 | includeLoose; includeNudge | Loose listed; >= 95 % Loose hits become Strict (nudged) |
| RGI-M3 | SNP on the first aligned reference residue; `Var` | not reported; any change reported |
| RGI-M4 | rRNA SNP on forward and reverse contigs, wild type | two Strict hits, position/letters as RGI; wild type none |
| RGI-M5 | Wrong model type, unreadable SNP, variant model without SNPs | ArgumentException; ignored |

### 4.y PointFinder (B17 WP19)

`MetagenomicsAnalyzer_PointFinder_Tests` (47 cases); expected values are the output of ResFinder 4.7.3 (BLAST+ 2.12.0) on the
embedded database (geneA 70 codons, RNA gene rnaB, promoter gene geneC-promoter-size-40bp, stop-codon / indel / required rows)
and the generated contigs: `tools/review/oracles/B17/pointfinder_fixture.py`. Each case checks genes found, variations,
resistant antibiotics, `PointFinder_results.txt` and `PointFinder_table.txt` (default and `-u`).

| ID | Case | Expected |
|----|------|----------|
| PF-M1 | Listed substitution S12L and unlisted V17W; reverse strand; split gene on two contigs | S12L known (nalidixic acid, ciprofloxacin, PMID 111); V17W only with unknown report; 98.0952 % identity; two regions for the split gene |
| PF-M2 | Required mutation (T15I needs D13G) present / missing | resistant ampicillin only when D13G is also found |
| PF-M3 | In-frame deletion H22del, insertion I19delinsIA, frameshift, premature stop F30* | names, nucleotide changes and stop of the loop as ResFinder; stop-codon drug printed character by character (`R, I, F, ...`) |
| PF-M4 | RNA gene r.100A>G, r.150delA; promoter n.-12C>T | nucleotide comparison; promoter listed as `geneC-promoter` |
| PF-M5 | Gene covered 28 % | "Gene found with coverage, 0.285714, below minimum coverage threshold: 0.6" |
| PF-M6 | Legacy `resistens-overview.txt` | drug and PMID strings joined character by character |
| PF-M7 | `Genes`; `CorrectReferenceDefects`; invalid thresholds, unknown gene, missing reference, unreadable row, null arguments | text of `-g` run; drug listed by name; exceptions |

### 4.z AMRFinderPlus (B17 WP20)

`MetagenomicsAnalyzer_AmrFinder_Tests` (13 cases); expected reports and search rows are the output of `amrfinder` 4.2.22 /
BLAST+ 2.17.0 / HMMER 3.4 on the embedded fixture database (`tools/review/oracles/B17/amrfinder_fixture.py`).

| ID | Case | Expected |
|----|------|----------|
| AMR-M1 | Proteins, contigs, both with annotation; `--plus` | report identical to `amrfinder --print_node` |
| AMR-M2 | Core only (no `--plus`); `--ident_min 0.95 --coverage_min 0.8` | report identical |
| AMR-M3 | Curated rule of aac(3)-IIa (98 %) failed at 95.10 % | named at the parent node aac(3)-II |
| AMR-M4 | 89.72 % identity (below default 90 %) passing only the parent HMM | method HMM, NF000384.1 |
| AMR-M5 | Classification of stored BLAST+ / HMMER output | report identical |
| AMR-M6 | Word-size-5 blastp and tblastn searches | HSP rows identical to BLAST+ |
| AMR-M7 | Invalid input and options; protein with > 20 X | exceptions; skipped |

### 4.z AMRFinderPlus `--organism` (B17 WP23)

`MetagenomicsAnalyzer_AmrOrganism_Tests` (7 cases) and the Metagenomics MCP tests; expected reports are the output of
`amrfinder -O Escherichia --plus [--mutation_all] [--report_common]` 4.2.22 and `stxtyper` 1.0.45 on the embedded Escherichia
fixture (`tools/review/oracles/B17/amrfinder_organism_fixture.py`).

| ID | Case | Expected |
|----|------|----------|
| AMRO-M1 | Proteins with soxS A12S, gyrB D426N + K447E, acrR G28R; acrR truncated / with a stop; wild-type gyrB | POINTP rows; `--mutation_all` table identical |
| AMRO-M2 | Contigs: the same genes, 16S rrsB A523C, rrsC A964G + G527T on both strands, arsB (suppressed) | POINTX / POINTN rows; suppressed protein absent |
| AMRO-M3 | `--report_common` | the suppressed protein arsB is reported |
| AMRO-M4 | Escherichia, `--plus`, stx2a operon and a minus-strand operon with a frameshift | StxTyper rows COMPLETE / FRAMESHIFT |
| AMRO-M5 | Unknown organism; `--report_common` without organism or `--plus`; `--mutation_all` without organism; Escherichia + `--plus` without `stx.prot` | exceptions; no table |

### RGI contig input (WP21)

| ID | Case | Expected |
|----|------|----------|
| RGIC-M1 | `FindResistanceGenesInContigs` on the oracle cases (homolog / variant / overexpression / rRNA, Loose, `--include_nudge`, both nudge directions, both strands) | RGI 6.0.8 rows, bit scores, E-values |
| RGIC-M2 | `PredictGenesProdigal`: masked N run, ambiguity codes, partial genes | Prodigal 2.6.3 `-m -n -p single` genes and proteins |
| RGIC-M3 | 19 999 / 20 000 nt, `--low_quality` | metagenomic / single mode |
| RGIC-M4 | no ORF | nothing reported (rRNA included) |
| RGIC-M5 | invalid input | exceptions |
| RGIC-M6 | query with `*`, B, Z | `blastp` E-value and bit score |

### 4.z Read input (B17 WP22)

`MetagenomicsAnalyzer_ReadResistance_Tests`; expected values are the output of ResFinder 4.7.3 with read input and `kma`
1.4.14 (`tools/review/oracles/B17/kma_fixture.py`).

| ID | Case | Expected |
|----|------|----------|
| RD1 | single-end, paired and nanopore-style reads over the PointFinder fixture and two acquired-gene classes (9 runs) | genes, identity, coverage, depth, positions, variations, resistant antibiotics, both text files equal ResFinder |
| RD2 | `KmaMapReads` on one acquired database | every `.res` column equals `kma` |
| RD3 | null input, unpaired mate list, threshold outside 0-1, unknown gene, no reads | exceptions / empty result |

Differential tests (random data): `kma_oracle.py`, `kma_resfinder_oracle.py`.

### 4.z ResFinder run: per-class databases, phenotype, result files (B17 WP26)

`MetagenomicsAnalyzer_ResFinderRun_Tests`; inputs and expected values are written by
`tools/review/oracles/B17/resfinder_run_fixture.py` from ResFinder 4.7.3.

| ID | Case | Expected |
|----|------|----------|
| RF1 | two classes with genes 98 % identical, one contig | both genes (one database per class); one class: the better one only |
| RF2 | contigs: genes, a split-free partial gene, a gyrase-like point mutation, species `ecoli` | JSON regions and phenotypes, `pheno_table.txt`, panel table (row order free), five text files equal ResFinder |
| RF3 | the same as 100 bp reads (KMA) | as RF2 |
| RF4 | no species, no point database | no panel table; point-table antibiotics absent |
| RF5 | found gene without a phenotype row; null / invalid arguments | exceptions |

Differential tests (random data, genes of resfinder_db, pointfinder_db, disinfinder_db): `resfinder_run_oracle.py`
(contigs and `--reads`).

---

### 4.z AMRFinderPlus `-g` GFF files (B17 WP27)

`MetagenomicsAnalyzer_AmrGff_Tests`; the expected reports are the output of the unmodified `amrfinder` 4.2.22 on the GFF
files of `TestData/AmrGff` (`tools/review/oracles/B17/amrfinder_gff_oracle.py fixtures`).

| ID | Case | Expected |
|----|------|----------|
| AMR-G1 | One GFF file of each `--annotation_format` (bakta ... standard; `--pgap` with `lcl|` contigs) | report identical to `amrfinder -p -n -g` |
| AMR-G2 | Percent encoding, `project:` prefix, gene + CDS rows of one locus | one locus |
| AMR-G3 | PGAP `project:accession` | `gnl|project|accession` |
| AMR-G4 | Malformed line, unknown protein / contig, duplicate identifier, `--pgap` with another format | exceptions as `gff_check` |
| AMR-L1 | `--list_organisms`: union of the three organism tables | sorted ordinally, the line of `amrfinder` (`..._AmrOrganism_Tests`) |

### 4.z `rgi bwt` (B17 WP27)

`MetagenomicsAnalyzer_RgiBwt_Tests`; expected values are the outputs of `kma` 1.4.14 and RGI's `app/BWT.py`
(`TestData/RgiBwt`, built by `tools/review/oracles/B17/kma_sam_fixture.py`).

| ID | Test | Expected |
|----|------|----------|
| BWT1 | `KmaMapReadsToSam_GivesTheFilesOfKma` (7 cases: paired, interleaved with an odd read, FASTA, reverse-strand pairs, soft clips, rejected template, inserted VCF position, several candidates) | SAM, `.res`, `.fsa`, `.vcf` rows of `kma` |
| BWT2 | `RgiBwtReport_GivesTheReportsOfRgi` (6 cases: KMA, Bowtie2 with and without baits, BWA) | every report file of `BWT.py` |
| BWT3 | `KmaMapReadsToSam_ThenRgiBwtReport_CountsTheReadsOfTheAllele` | one allele, four records |

`MetagenomicsAnalyzer_RgiBwtBwa_Tests` (B17 WP29, `rgi bwt -a bwa`); expected values are `bwa` 0.7.17-r1188 SAM and
`BWT.py`'s reports (`TestData/RgiBwt/bwa_mem_cases.json.gz`, built by `tools/review/oracles/B17/rgi_bwa_fixture.py`).

| ID | Test | Expected |
|----|------|----------|
| BWA1 | `BwaMapReadsToSam_GivesTheSamOfBwaMem` (7 cases: proper pairs, supplementary, XA, unpaired with `-M` secondary, FASTA reads, unequal files, ambiguity codes) | SAM lines of `bwa mem` |
| BWA2 | `RgiBwtReport_ReadsMappedByBwa_GivesTheReportsOfRgi` (paired, unpaired) | report files of `BWT.py` |
| BWA3 | `BwaMapReadsToSam_NamesAndUnpairedReads`, `..._WrongInput_Throws` | name cutting (kseq, `/1`), errors |

## 5. Test Files

- `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_FindAntibioticResistanceGenes_Tests.cs` (canonical)
- `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Alignment/BlastNucleotideSearch_Tests.cs`
- `FindResistanceGenes_*` in `MetagenomicsAnalyzerTests.cs`; Fuzzing / Properties / Metamorphic / Combinatorial metagenomics fixtures
- `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_PointFinder_Tests.cs`
- `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_ResFinderRun_Tests.cs` (+ `.Data.cs`)
- `tests/Seqeron/Seqeron.Mcp.Metagenomics.Tests/RunResFinderTests.cs`
- `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_ReadResistance_Tests.cs`
- `tests/Seqeron/Seqeron.Mcp.Metagenomics.Tests/FindResistanceFromReadsTests.cs`
- `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_AmrFinder_Tests.cs`
- `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_RgiContigs_Tests.cs` (fixture `TestData/Rgi/rgi_contig_cases.json.gz`)
- `tests/Seqeron/Seqeron.Mcp.Metagenomics.Tests/FindResistanceGenesInContigsTests.cs`
- `tests/Seqeron/Seqeron.Mcp.Metagenomics.Tests/FindResistanceGenesTests.cs`, `FindPointMutationsTests.cs`, `FindAmrElementsTests.cs`
- `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_AmrGff_Tests.cs`
