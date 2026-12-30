# Evidence Artifact: META-RESIST-001

**Test Unit ID:** META-RESIST-001
**Algorithm:** Antibiotic Resistance Gene Detection (ResFinder-style acquired-gene detection)
**Date Collected:** 2026-06-13

---

## Online Sources

### Zankari et al. (2012), "Identification of acquired antimicrobial resistance genes", J Antimicrob Chemother 67(11):2640–2644

**URL:** https://academic.oup.com/jac/article/67/11/2640/707208
**Accessed:** 2026-06-13 (fetched via WebFetch of the article URL above)
**Authority rank:** 1 (peer-reviewed paper; original ResFinder publication)

**Key Extracted Points:**

1. **Core method:** "All genes from the ResFinder database were BLASTed against the assembled genome, and the best-matching genes were given as output." Detection is BLAST of each database gene vs the query, reporting the best-matching gene.
2. **Coverage / length cutoff:** "For a gene to be reported, it has to cover at least 2/5 of the length of the resistance gene in the database." (i.e. minimum coverage relative to the *reference* gene length.)
3. **Default identity:** "The default ID is 100%." The user can select a %ID threshold.
4. **Percent identity definition:** %ID is "the percentage of nucleotides that are identical between the best-matching resistance gene in the database and the corresponding sequence in the genome."
5. **Selected operating threshold in study:** "A ResFinder threshold of ID = 98.00% was selected, as previous tests of ResFinder had shown that a threshold lower than this gives too much noise (e.g. fragments of genes)."

### ResFinder GitHub repository (genomicepidemiology/resfinder)

**URL:** https://github.com/genomicepidemiology/resfinder
**Accessed:** 2026-06-13 (fetched via WebFetch of the repository README)
**Authority rank:** 3 (reference implementation)

**Key Extracted Points:**

1. **Default identity threshold (-t):** `CGE_RESFINDER_GENE_ID` default 0.80 — "Minimum threshold for identity."
2. **Default coverage threshold (-l):** `CGE_RESFINDER_GENE_COV` default 0.60 — "Minimum (breadth-of) coverage of ResFinder within the range 0–1."
3. **Coverage meaning:** breadth-of-coverage = proportion of a reference gene's sequence covered by the alignment (0–1).

### Mahfouz et al. / pipeline validation, Sci Rep (2023) 13:15543 (carbapenem-resistant K. pneumoniae)

**URL:** https://www.nature.com/articles/s41598-023-42154-6
**Accessed:** 2026-06-13 (fetched via WebFetch; abstract/methods)
**Authority rank:** 1 (peer-reviewed)

**Key Extracted Points:**

1. **Operating thresholds:** ResFinder uses "98% identity" and "60% coverage".
2. **Reason for 60% coverage:** "to ensure that genes lying on the edge of a contig or spread over two contigs are not missed, due to non-perfect assembly." Coverage is the proportion of the reference gene sequence matched in the assembly.

### Benchmarking of AMR-gene identification methods, JAC (2016) 71(9):2484–2492

**URL:** https://academic.oup.com/jac/article/71/9/2484/2238319
**Accessed:** 2026-06-13 (fetched via WebFetch)
**Authority rank:** 1 (peer-reviewed)

**Key Extracted Points:**

1. **Thresholds confirmed:** ResFinder is operated at "98% identity" and "60% coverage"; coverage is defined relative to the reference gene length.

### Heng Li, "On the definition of sequence identity" (lh3.github.io, 2018)

**URL:** https://lh3.github.io/2018/11/25/on-the-definition-of-sequence-identity
**Accessed:** 2026-06-13 (fetched via WebFetch)
**Authority rank:** 3 (well-cited reference by the samtools/minimap2 author)

**Key Extracted Points:**

1. **BLAST identity formula:** BLAST identity = "the number of matching bases over the number of alignment columns." The denominator (alignment length) includes M/I/D columns; in a gapless alignment there are no gap columns, so the denominator equals the number of aligned positions. Worked example: 43 matches over 50 columns → 86%.

### CARD Resistance Gene Identifier (RGI) — McMaster (best-hit / identity criteria)

**URL:** https://card.mcmaster.ca/analyze/rgi (and arpcard/rgi docs, via WebSearch 2026-06-13)
**Accessed:** 2026-06-13 (retrieved via WebSearch summary of card.mcmaster.ca and github.com/arpcard/rgi)
**Authority rank:** 5 (curated database / reference tool documentation)

**Key Extracted Points:**

1. **Perfect match:** "A Perfect RGI match is 100% identical to the reference protein sequence along its entire length" — confirms identity=1.0 at full coverage is the unambiguous top of the scale.
2. **Best-hit selection:** RGI ranks candidate matches by alignment bit-score (best hit reported); corroborates ResFinder's "best-matching gene" single-output convention.

---

### Reference code opened in the 2026-12-23 review

- PyPI `cgecore` 2.0.1 `blaster/blaster.py` (ResFinder hit selection, identity and coverage formulas) and PyPI `resfinder` 4.7.3 (`run_resfinder.py`, `cge/resfinder.py`, `cge/config.py`: identity 0.8, coverage 0.6, `acq_overlap` 30).
- arpcard/rgi `app/HomologModel.py`, `app/Base.py`, `app/Blast.py`, `app/Diamond.py`, `app/MainBase.py` (raw.githubusercontent.com).
- Oracle `tools/review/oracles/B17/resistance_oracle.py` (runs `Blaster` with BLAST+ 2.12.0).
- NCBI BLAST+ core sources (raw.githubusercontent.com, `ncbi-cxx-toolkit-public`, `src/algo/blast/core` and `api/blast_nucl_options.cpp`): `na_ungapped.c`, `blast_nalookup.c`, `blast_extend.c`, `greedy_align.c`, `blast_gapalign.c`, `blast_traceback.c`, `blast_engine.c`, `blast_hits.c`, `blast_itree.c`, `blast_parameters.c`, `blast_setup.c`, `blast_stat.c` (the megablast pipeline ported as `BlastNucleotideSearch`).
- Word finder and packing: `core/{blast_lookup,blast_nascan,blast_util}.c`, `api/blast_objmgr_tools.cpp` (`s_Ncbi4naToNcbi2na`), `util/random_gen.{cpp,hpp}` (`CRandom`).
- Oracle `tools/review/oracles/B17/blastn_oracle.py` (`blastn` 2.12.0, default task, `-dust no -subject`).
- Reference code opened in the 2026-12-25 review (B17 WP19, PointFinder): PyPI `resfinder` 4.7.3 `cge/pointfinder.py` (the GitHub `master` clone is the older 4.3.3 and differs: RNA genes, promoter renaming, indel end positions, the `n.` / `r.` known-mutation branches), `cge/phenotype2genotype/{res_profile,isolate,feature}.py`, `cge/output/{std_results,gene_result,seq_variation_result}.py`, `run_resfinder.py`, `cge/config.py`; `cgecore` 2.0.1 `blaster/blaster.py`; pointfinder_db 4.2.0 (README table format, `phenotypes.txt`, `resistens-overview.txt`, `genes.txt`, `RNA_genes.txt`). Oracle `tools/review/oracles/B17/pointfinder_oracle.py` runs the unmodified `resfinder` command line; `pointfinder_fixture.py` prints the unit-test values.
- Correction: the earlier "one best gene per contig" reading was wrong: ResFinder keeps the best gene per contig locus. The gapless-model assumption below is withdrawn.

- B17 WP26 (2026-12-25): PyPI `resfinder` 4.7.3 `run_resfinder.py`, `cge/{resfinder,config,pointfinder}.py`, `cge/output/{std_results,gene_result,phenotype_result,seq_variation_result,table,exceptions}.py`, `cge/phenotype2genotype/{res_profile,isolate,feature,dbhit,abclassdef,phenodbpoint,res_sumtable}.py`, `amr_abbreviations.md`, `species_abbreviations.md`, `environment_variables.md`; `cgecore` 2.0.1 `blaster/blaster.py`, `cgefinder.py`; `cgelib` 0.7.5 `output/result.py`, `parserdict.py`, `valueparsers.py`, `templates_json/beone/beone.json`, `utils/loaders_mixin.py`; `tabulate` 0.10.0; databases resfinder_db (commit eb6c21ae), pointfinder_db (3bd7d5ef), disinfinder_db (bitbucket.org/genomicepidemiology). Oracles `resfinder_run_oracle.py`, `resfinder_run_fixture.py` run the unmodified command line.

### RGI contig input (WP21)

- arpcard/rgi commit c3b6446 (6.0.8): `app/ORF.py`, `RGI.py`, `Filter.py`, `HomologModel.py`, `Base.py`,
  `RrnaModel.py`. Prodigal tag v2.6.3 source (hyattpd/Prodigal): `main.c`, `sequence.c`, `node.c`, `gene.c`.
  NCBI `blast_setup.c`, `blast_stat.c` (only X is an ambiguous residue for protein queries).
- Oracles: Debian `prodigal` 2.6.3, BLAST+ 2.12.0, `pyrodigal` 3.7.1 (imported by RGI; its gene calls differ from the
  binary on some inputs, the binary is the reference). RGI is not on PyPI; it was run from the git clone.
- `rgi_contig_oracle.py`: 40 cases for each of seeds 1-10, 0 differ after the fixes (for example seed 10: 1554 protein
  hits, 11 rRNA hits). `prodigal_oracle.py`: seeds 2-4, 0 of 180 cases differ. `rgi_models_oracle.py` seeds 1, 2 with
  30 % of queries ending in `*`: 600 cases (8276 hits), 0 differ.

### Read input (WP22)

- KMA 1.4.14 source (https://bitbucket.org/genomicepidemiology/kma, tag 1.4.14): `kma.c` (defaults, `-cge`, `-1t1`,
  `-apm`, `-ont`), `runinput.c`, `savekmers.c`, `ankers.c`, `alnfrags.c`, `updatescores.c`, `align.c`, `chain.c`,
  `nw.c`, `conclave.c`, `assembly.c`, `runkma.c`, `stdstat.c`, `printconsensus.c`.
- ResFinder 4.7.3 (PyPI): `run_resfinder.py`, `cge/pointfinder.py`, `cge/output/std_results.py`; cgecore 2.0.1
  `cgefinder.py`.
- Oracles: Debian package `kma` 1.4.14-2; the ResFinder 4.7.3 command line with `-ifq` / `--nanopore`; resfinder_db and
  pointfinder_db (bitbucket.org/genomicepidemiology, master).

---

## Documented Corner Cases and Failure Modes

### From Zankari et al. (2012)

1. **Low-identity noise / gene fragments:** thresholds below ~98% ID "gives too much noise (e.g. fragments of genes)" — sub-threshold matches must be rejected, not reported.
2. **Coverage floor:** a partial hit below 2/5 (≥60% in later versions) of the reference length is not reported.

### From Sci Rep (2023)

1. **Genes split across contigs / contig edges:** the 60% coverage floor exists precisely so edge / fragmented genes are still detectable; a hit need not span the full reference.

---

## Test Datasets

### Dataset: Synthetic exact-and-mismatch nucleotide cases (derived from BLAST identity definition)

**Source:** Heng Li (2018) identity formula; Zankari et al. (2012) coverage and best-match rules.

Because CARD/ResFinder databases are large curated tables that cannot be reproduced verbatim, the
implementation is a generic detector taking caller-supplied reference genes and thresholds; expected
values below are derived arithmetically from the cited formulas (identity = matches / alignment-length,
coverage = window / reference-length), not from any hard-coded gene list.

| Case | Contig | Reference gene | Expected %ID | Expected coverage |
|------|--------|----------------|--------------|-------------------|
| Exact full-length | `AAACGTACGT` contains `CGTACGT` | `CGTACGT` (len 7) | 7/7 = 1.0 | 7/7 = 1.0 |
| One mismatch, full length | `CGTTCGT` vs `CGTACGT` | `CGTACGT` (len 7) | 6/7 ≈ 0.857142857 | 1.0 |
| Partial (edge), 4 of 7 bases | contig ends with `CGTA`, ref `CGTACGT` | `CGTACGT` (len 7) | 4/4 = 1.0 | 4/7 ≈ 0.571428571 |

---

## Assumptions

None for the alignment model (the `blastn` megablast heuristic on both strands). Declared differences from the reference programs are listed in the algorithm document §5.4.

---

## Recommendations for Test Coverage

1. **MUST Test:** Exact full-length match → %ID=1.0, coverage=1.0, reported. — Evidence: Zankari (2012) best-match; Heng Li identity.
2. **MUST Test:** Single-mismatch full-length → %ID=6/7, coverage=1.0. — Evidence: Heng Li identity = matches/columns.
3. **MUST Test:** Contig-edge partial hit (coverage < 1) still scored by reference length; passes if ≥ coverage threshold. — Evidence: Zankari (2012) 2/5 rule; Sci Rep (2023) edge rationale.
4. **MUST Test:** Below identity threshold → not reported. — Evidence: Zankari (2012) noise/fragment rule.
5. **MUST Test:** Below coverage threshold → not reported. — Evidence: Zankari (2012) coverage floor.
6. **MUST Test:** Best-matching gene only (identity × coverage) reported per contig locus. — Evidence: Zankari (2012) "best-matching genes"; RGI best hit.
7. **MUST Test:** Default thresholds equal ResFinder values (0.90 ID / 0.60 cov). — Evidence: ResFinder web service / GitHub README.
8. **SHOULD Test:** null/empty/invalid-threshold inputs raise the documented exceptions. — Rationale: contract robustness.
9. **COULD Test:** tie-break by coverage when identity ties. — Rationale: deterministic selection.

---

## References

1. Zankari E, Hasman H, Cosentino S, et al. (2012). Identification of acquired antimicrobial resistance genes. J Antimicrob Chemother 67(11):2640–2644. https://academic.oup.com/jac/article/67/11/2640/707208
2. genomicepidemiology/resfinder (reference implementation, README defaults). https://github.com/genomicepidemiology/resfinder
3. Pipeline validation for identification of AMR genes in carbapenem-resistant K. pneumoniae (2023). Sci Rep 13. https://www.nature.com/articles/s41598-023-42154-6
4. Clausen PTLC, et al. / Benchmarking of methods for identification of antimicrobial resistance genes (2016). J Antimicrob Chemother 71(9):2484–2492. https://academic.oup.com/jac/article/71/9/2484/2238319
5. Li H (2018). On the definition of sequence identity. https://lh3.github.io/2018/11/25/on-the-definition-of-sequence-identity
6. Alcock BP, et al. CARD Resistance Gene Identifier (RGI). https://card.mcmaster.ca/analyze/rgi

---

## Change History

- **2026-12-25**: review B17 WP29: `rgi bwt -a bwa`. Opened: arpcard/rgi c3b6446 `app/BWT.py`
  (`align_bwa_single_end_mapping`, `align_bwa_paired_end_mapping`, `create_index`, `run`); lh3/bwa v0.7.17 `bwamem.c`
  (`mem_chain`, `test_and_merge`), `kbtree.h`, `fastmap.c` (batch size per thread). Reference binary: apt `bwa` 0.7.17-7.
  Oracles `tools/review/oracles/B17/rgi_bwa_sam_oracle.py`, `rgi_bwt_oracle.py` (bwa mode); fixture `rgi_bwa_fixture.py`.

- **2026-12-25**: review B17 WP27: `rgi bwt`. Opened: arpcard/rgi c3b6446 `app/BWT.py`, `app/MainBase.py`; KMA 1.4.14
  sources (memory mode, k-mer mapping, ConClave, assembly, SAM, VCF); samtools 1.19.2, htslib 1.19.1, bedtools 2.31.1,
  bamtools 2.5.2 sources. Oracles `tools/review/oracles/B17/kma_sam_oracle.py` (kma 1.4.14) and `rgi_bwt_oracle.py`
  (unmodified `BWT.py`); fixture `kma_sam_fixture.py`.

- **2026-12-25**: review B17 WP27: `amrfinder -g` / `--annotation_format` / `--pgap`. Opened: ncbi/amr tag
  `amrfinder_v4.2.22` (`gff.cpp`, `gff.hpp`, `gff_check.cpp`, `amrfinder.cpp`, `amr_report.cpp`, `common.cpp/.hpp`;
  cloned and built). Oracle `tools/review/oracles/B17/amrfinder_gff_oracle.py`.

- **2026-12-25**: review B17 WP23: AMRFinderPlus `--organism` and StxTyper. Opened: ncbi/amr tag `amrfinder_v4.2.22`
  (`amrfinder.cpp`, `amr_report.cpp`, `dna_mutation.cpp`, `disruption2genesymbol.cpp`, `alignment.cpp`, `seq.cpp`), ncbi/stxtyper
  tag `v1.0.45` (`stxtyper.cpp`, `seq.cpp`, `common.hpp`), the packaged `amrfinder` 4.2.22 with `stxtyper` 1.0.45 and `stx.prot`,
  AMRFinderPlus database 2026-10-29.1, BLAST+ 2.17.0, HMMER 3.4. Oracles `tools/review/oracles/B17/amrfinder_organism_oracle.py`,
  `stxtyper_oracle.py`, fixture `amrfinder_organism_fixture.py`.

- **2026-12-25**: review B17 WP20: AMRFinderPlus classification. Opened: ncbi/amr tag `amrfinder_v4.2.22` (built from
  source and run), AMRFinderPlus database 2026-10-29.1, BLAST+ 2.17.0 binaries (2.12.0 builds the ordinary,
  not the compressed, lookup at word size 5; see F4100 in ASSEMBLY-COMPLETE-001 Evidence), BLAST+ source (`blast_aalookup.c`, `blast_aascan.c`, `blast_stat.c`,
  `blast_parameters.c`, `blast_setup.c`, `blast_engine.c`). Oracle `tools/review/oracles/B17/amrfinder_oracle.py`.

- **2026-12-25**: review B17 WP21: RGI contig input (ORF calling and nudges); blastp query composition.

- **2026-12-25**: review B17 WP19: PointFinder (chromosomal point mutations) as ResFinder 4.7.3 reports them.

- **2026-12-23**: review B17: gapped two-strand search and ResFinder selection; RGI homolog model.

- **2026-06-13**: Initial documentation.
