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

5. **ResFinder / PointFinder on sequencing reads** (§2.7): KMA mapping — `KmaMapReads`,
   `FindAntibioticResistanceGenesInReads`, `FindPointMutationsInReads`.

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

ResFinder keeps one gene file — one BLAST database — per antibiotic class (`config`), and `Blaster` searches and
selects each database on its own: the competition and the split-gene combination happen within a class, so two
near-identical genes of different classes are both reported (B17 WP26).

A contig reports one best gene **per locus and class**, on either strand. Identity default: 0.90 is the web-service operating
point [3]; the ResFinder 4 command line defaults to 0.80 [2]; the 2012 publication used 100 % with 2/5 coverage [1].

### 2.1.1 Phenotype prediction and result files

`RunResFinder` / `RunResFinderOnReads` reproduce `run_resfinder.py` 4.7.3 [2] over a `ResFinderDatabase`
(`phenotypes.txt`, `antibiotic_classes.txt`, `config`, `phenotype_panels.txt`, optional DisinFinder database) and
optionally a `PointFinderDatabase`:

- every found gene is one feature `gene_accession` (its first hit); every variation one feature; features are looked up
  in the phenotype tables, required mutations applied (`res_profile.py`), and every antibiotic of the tables reported;
- `pheno_table.txt`: match grade 3 for a mutation, else 1 when the alignment length differs from the gene, 2 when the
  identity is below 100 %, else 3; the grade of an antibiotic is the highest; mutations are never listed as genetic
  background (ResFinder behaviour);
- species panel table: only a panel of exactly the species' name (the genus fallback of ResFinder does not work);
- JSON (`cgelib` 0.7.5 `Result`), `*_results_tab.txt`, `*_results_table.txt` (`tabulate` psql), `*_results.txt`,
  `*_Resistance_gene_seq.fsa`, `*_Hit_in_genome_seq.fsa`, including ResFinder's repetition of split-gene rows in the
  tables of later databases.

Checked against the unmodified reference by `tools/review/oracles/B17/resfinder_run_oracle.py`.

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
  (`-l_p`; 0.60 here, the value of ResFinder's environment-variable table, while the 4.7.3 command line applies
  0.01 when the option is not given; `-t_p` default 0.80). Genes named `x-promoter-size-Nbp` are reported as `x-promoter`, after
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

### 2.5 AMRFinderPlus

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

#### 2.5.1 `--organism` (B17 WP23)

`AmrFinderOptions.Organism` (with `GpipeOrganism`, `ReportCommon`, `MutationAll`) and the tables of `AmrOrganismData`
(`taxgroup.tsv`, `AMRProt-mutation.tsv`, `AMRProt-susceptible.tsv/.fa`, `AMRProt-suppress.tsv`, `AMR_DNA-<organism>.fa/.tsv`,
StxTyper's `stx.prot`; `AmrOrganismData.ReadDirectory`) add what `amrfinder --organism` does.

- **Organism** — blanks become `_`; `--gpipe_org` maps a GPipe name through `taxgroup.tsv` (an unknown name is a warning and
  no organism); an organism outside the taxgroup, mutation and susceptible tables is an error listing the possible ones;
  `--report_common` needs an organism and `--plus`.
- **Point mutations of proteins** — a hit on a `mutation` reference protein is searched for the listed mutations
  (`AmrSetSeqChanges`: SNPs, deletions, insertions, frameshift and stop symbols of `seq.cpp`, `StdMutation` and reported
  symbols); every mutation found is a `POINT` row (method POINTP for protein, POINTX for translated input) named from the
  table; `--mutation_all` also lists the other mutations seen (`UNKNOWN` ones as `AmrMutation` `Wildtype`/`Stop` changes).
- **Susceptible proteins** — an alignment to a `susceptible` reference below the table's identity cut-off, truncated or
  disrupted is reported as `POINT_DISRUPT` with the `<gene>_@<disruption>` symbol that `disruption2genesymbol` completes;
  for contigs `AMRProt-susceptible.fa` is searched with `tblastn -word_size 3 -evalue 1 -window_size 15 -threshold 100
  -dbsize 10000` as well.
- **Suppression** — the proteins of `AMRProt-suppress.tsv` for the organism (the proteins common to the taxonomy group) are
  not reported, unless `--report_common`; alien proteins of other organisms of the mutation tables are dropped.
- **Nucleotide mutations** — `blastn -evalue 1e-20 -dust no` of the contigs against `AMR_DNA-<organism>.fa`, then
  `dna_mutation`: each alignment is oriented to the reference strand and compared to the position table (method POINTN,
  `16S_A523C`-style symbols); the better of two alignments to one place replaces the other.
- **StxTyper** (Escherichia, `--plus`, nucleotide input) — `FindStxTyperHits` (§2.5.2).
- **Post-processing** (nucleotide input) — `disruption2genesymbol` symbols, then `deredundify` and the sort / unique of
  `amrfinder`.

#### 2.5.2 StxTyper 1.0.45

`tblastn` of the 160 `stx.prot` references (`-evalue 1e-10 -word_size 5 -gapextend 2 -db_gencode 11 -dbsize 10000
-comp_based_stats 0 -seg no`, without a task, so the BLAST+ defaults window 40 / threshold) against the contigs; the HSPs
of one reference are merged to find frameshifts (`Hsp::Merge` of StxTyper's own `seq.cpp`: introns up to 5000 nt, no
repeated-domain test); the Pareto-best HSPs of each (contig, strand, class, subunit) are paired to operons in four passes
(same class and identity above the class threshold, any class above the threshold, perfect pairs, any pair with twice the
intergenic distance; intergenic region up to 36 nt, slack 30); operons below 80 % identity are dropped, equivalent ones
removed and the remaining single subunits added. Rows: `stx<type>_operon`, element type VIRULENCE, subtype STX_TYPE, method
COMPLETE, COMPLETE_NOVEL, AMBIGUOUS, EXTENDED, PARTIAL, PARTIAL_CONTIG_END, FRAMESHIFT or INTERNAL_STOP; stx2 subtypes
2a / 2c / 2d are decided from residues 313, 319 of subunit A and 35 of subunit B.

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
  (§2.5; `ReadAmrGff` reads it from a GFF file), so no ORF calling applies to it.

### 2.7 Read input (ResFinder `-ifq`, KMA 1.4.14 [10])

ResFinder runs, per database, `kma -t_db DB -o OUT -e 1.0 (-i r | -ipe r1 r2) -apm p -cge -1t1 -t 1` (`--nanopore`
appends `-ont -md 5`), reads `.res` and `.aln` with cgecore `CGEFinder.kma`, and applies its thresholds to KMA's template
identity and coverage.

- **Input** — ends below Q20 (FASTQ) or N (FASTA) are trimmed; reads of fewer than 17 bases are dropped (single-end FASTQ:
  16); `-ont` also drops reads of mean quality below 10 (`eQual`).
- **Mapping** (`save_kmers`, 16-mers) — each read (pair: penalty pairing, +17) keeps the templates of best k-mer score on
  either strand (`-ont`: at least 90 % of it).
- **Alignment** — seed chaining and banded Needleman-Wunsch with reward 1, mismatch -3, gap opening -5, extension -1;
  reads of relative score below 0.5 are rejected (`-ont`: 0.25, and they must cover 70 % of the read or template).
- **ConClave 1** — every read goes to the candidate template with the highest total alignment score (`-ont`: highest score
  per template length).
- **Assembly** — column counts give the consensus; a base that does not pass McNemar's test is written in lower case
  (`-ont`: also needs 70 % support, gaps are replaced by the most frequent base, depth below 10 is lower case, seeds are
  trimmed by 2 bp).
- **Statistics** — template identity / coverage, query identity / coverage, depth, expected score (x87 extended precision),
  `q_value`, `p_value`; a template is reported when `p_value <= 1` and `score > expected`, or `score >= 0.5 length`.
- **ResFinder** — acquired genes: identity and coverage thresholds on the printed values; the alignment is cut to the first
  and last aligned consensus base. PointFinder: hits below 1 % coverage or the identity threshold are excluded from the
  phenotypes (the coverage threshold is not applied), mismatches are read from the alignment as for BLAST hits.

KMA defects reproduced by default (`CorrectReferenceDefects` removes them): a read pair is stored as a proper pair even
when no template took both mates, and ConClave then assigns it to whatever template its buffer holds; in a pair that is
not proper the second mate reads its candidate list one element too early. ResFinder defects reproduced by default: an
excluded hit's mutations are still listed in the text files; `x-promoter-size-Nbp` genes get a second "No hit found"
entry; RNA genes get the protein table layout (the whole template name is looked up in the RNA gene list).

### Sequencing reads against CARD: `rgi bwt`

`KmaMapReadsToSam` and `RgiBwtReport` (B17 WP27) follow RGI's `app/BWT.py` (commit c3b6446). With the default aligner,
KMA, the reads are mapped as by `kma -mem_mode -ex_mode -1t1 -vcf -sam` (`-ipe`, or `-int` for one file): every read or
pair is scored by its k-mer hits only (no quick pre-check, pairing `-apm u`, penalties 1 / -2 / -3 / -1), ConClave
assigns it to one template, the templates passing the p-value or score-per-length test are aligned and assembled, and
SAM, `.res`, `.fsa` and `.vcf` are written. The report step repeats what `rgi` does with the SAM of any of its aligners:
`samtools fixmate` and `sort`, `samtools flagstat` / `bamtools stats`, per-reference `idxstats` / coverage
(`bedtools genomecov`: deletions are not covered, skipped regions are), MAPQ and mate-pair linkage, CARD annotation
from `card.json` (and `index-for-model-sequences.txt` for `--include_wildcard`), KMA's depth, consensus and SNPs, the
gene table and, with `--include_baits`, the bait statistics. The reference FASTA, `card.json` and the bait files are
caller-supplied; a Bowtie2 SAM is accepted, that aligner is not ported.

With `-a bwa` the reads are mapped by `BwaMapReadsToSam`: the `BWT.py` command lines `bwa mem` (two files, pairs) and
`bwa mem -M` (one file, unpaired reads; a shorter hit of a split read is then secondary, 0x100, not supplementary) over
the library's BWA 0.7.17 port (`Seqeron.Genomics.Alignment.BwaMemIndex`: SMEMs with re-seeding, chaining, chain
filtering, banded extension with Z-drop, mate rescue, pairing, MAPQ, XA / SA tags). Reference and read names end at the
first white space, reads without a partner at the end of the longer file are ignored, and `threads` (`rgi --threads`)
sets the 10,000,000-bases-per-thread batches of the insert-size estimate. An externally written BWA SAM is accepted too.

## 3. Contract

| Method | Inputs | Output |
|--------|--------|--------|
| `FindAntibioticResistanceGenes` | contigs, reference genes, identity 0.90, coverage 0.60, wordSize 28, allowedOverlap 30 | `ResistanceHit` (identity, coverage, 1-based contig/reference coordinates, strand, gaps, split flag) |
| `FindResistanceGenesByProteinHomology` | proteins, `ResistanceModel`s, includeLoose false, maxEValue 10 | `RgiHit` per HSP (category, bit score, E-value, identity, coverage, 1-based query/model coordinates) |
| `FindResistanceGenesByProteinModels` | proteins, `RgiModel`s (homolog, variant, overexpression), includeLoose, includeNudge | `RgiModelHit` (category, nudged, mutation, bit score, E-value, coordinates) |
| `FindResistanceGenesByRrnaModels` | contigs, rRNA `RgiModel`s, includeLoose, includeNudge | `RgiModelHit` per HSP and SNP (contig and gene coordinates, strand) |
| `FindResistanceGenesInContigs` | contigs (IUPAC), `RgiModel`s of any type, `RgiContigOptions` (LowQuality, IncludeLoose, IncludeNudge, MaxEValue 10, MetagenomicModels) | `RgiContigAnalysis`: mode, ORFs, `RgiContigHit` (protein hit, ORF, contig coordinates, nudge columns), rRNA hits |
| `FindPointMutations` | contigs, `PointFinderDatabase` (`Parse` of the species files), identity 0.80, coverage 0.60, unknown / ignore-indels / ignore-stops switches, genes | `PointFinderResult`: regions (identity, coverage, coordinates), variants (name, type, position, codons, amino acids, known), phenotype per antibiotic, ResFinder's two text reports |
| `RunResFinder` / `RunResFinderOnReads` | contigs or reads (+ mates), `ResFinderDatabase`, `ResFinderRunOptions` (identity 0.90, coverage 0.60, overlap 30, species, sample name, PointFinder options), optional `PointFinderDatabase` | `ResFinderRunResult`: genes, point mutations, phenotype per antibiotic, result summary, JSON, phenotype tables, text files |
| `KmaMapReads` | database (header, sequence), reads, mates, `KmaOptions` (EValue 1.0, Nanopore, MinimumDepth, CorrectReferenceDefects) | `KmaHit` per `.res` line with its `.aln` alignment, in template order |
| `FindAntibioticResistanceGenesInReads` | reads, mates, reference genes (one KMA database per class), identity 0.90, coverage 0.60, `KmaOptions` | `ReadResistanceHit` (identity, coverage, depth, ResFinder's reference positions, alignment) |
| `FindPointMutationsInReads` | reads, mates, `PointFinderDatabase`, `PointFinderOptions` (with `Nanopore`), KMA index records (default: the genes in file-name order) | `PointFinderResult` (regions with depth, no contig coordinates) |
| `FindAmrElements` | `AmrFinderDatabase` (`Parse` of fam.tsv, AMRProt.fa, AMR.LIB), proteins and/or contigs, annotation (required for both), `AmrFinderOptions` (Plus false, MinIdentity null, MinPartialCoverage 0.5, ReportAllEqual false, TranslationTable 11) | `AmrFinderHit` rows in `amrfinder` order; `ToAmrFinderTsv` |
| `ReadAmrGff` (`-g`, `--annotation_format`, `--pgap`) | GFF text, protein and contig records (defline, sequence), `AmrAnnotationFormat` (Genbank) | the annotation of `FindAmrElements`, identifiers being the first word of the deflines; errors as `gff_check` |
| `AmrOrganismData.ToOrganismList` (`--list_organisms`) | the organism tables | the line `amrfinder` prints; `Organisms` holds the names |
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
Read input: `MetagenomicsAnalyzer.KmaMapping.cs` (index, k-mer mapping), `.KmaAlignment.cs` (seeds, chaining, NW),
`.Kma.cs` (input, ConClave, assembly, statistics), `.KmaSam.cs` (`rgi bwt`'s command line: memory mode, SAM, VCF),
`.ReadResistance.cs` (ResFinder / PointFinder), `.BwaSam.cs` (`rgi bwt -a bwa`) and `.RgiBwt.cs` (`rgi bwt` reports). KMA's scoring
(affine gaps, its own seed chaining and tie rules) differs from the repository's aligners, whose results it must not
change, so it is a port; PointFinder's mismatch caller, report and phenotype code are shared with the contig path.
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
(`search`). BLAST+ 2.12.0 is not a reference for `tblastn -word_size 5 -threshold 100`: it builds the ordinary BLOSUM62
lookup at word size 5 (only identical words reach T = 100), 2.17.0 the compressed one (`BlastLongWordRules`). `amrfinder_fixture.py` builds the unit-test fixture and records its reports.

RGI contig input: `tools/review/oracles/B17/rgi_contig_oracle.py` runs the unmodified `RGI` class (commit c3b6446,
Prodigal 2.6.3, BLAST+ 2.12.0) on contigs cut from random genomes with N runs and ambiguity codes; `prodigal_oracle.py`
compares the gene calls with the Prodigal binary; `rgi_contig_fixture.py` builds the unit-test fixture.
`blastp_composition_oracle.py` checks queries with B, Z, X and `*` (3040 HSPs, 0 differ).

Read input: `kma_oracle.py` compares every `.res` line and `.aln` block with `kma` 1.4.14 (Debian 1.4.14-2) on random
databases and single-end / paired FASTA / FASTQ reads: 3000 cases (4089 lines, 1.86 M alignment columns) and, with
`-ont -md`, 1500 cases (1142 lines), 0 differ (cases on which `kma` itself crashed are excluded). `kma_resfinder_oracle.py`
runs ResFinder 4.7.3 with read input on resfinder_db and pointfinder_db against `FindAntibioticResistanceGenesInReads` and
`FindPointMutationsInReads` (genes, identity, coverage, depth, positions, variations, resistant antibiotics, both text
files): 300 cases, 0 differ; with `--nanopore` 200 cases, 0 differ. 100 further nanopore cases with 40 % paired reads
were run before the assembly's `-mrc` filter was added and differed only in depth (5 cases). `kma_fixture.py` builds the
unit-test values.

`rgi bwt`: `kma_sam_oracle.py` compares the SAM records (all but `@PG`), `.res`, `.fsa` and `.vcf` rows of
`kma` 1.4.14 `-t 1` with `KmaMapReadsToSam`: 1499 random cases (188 156 SAM lines, 468 852 VCF rows), 0 differ (one case
on which `kma` failed excluded). `rgi_bwt_oracle.py` runs the unmodified `BWT.py` with KMA, Bowtie2 2.5.2, BWA 0.7.17,
samtools 1.19.2, bamtools 2.5.2 and bedtools 2.31.1 on synthetic CARD data: over 2400 report files (the rows of the
tables byte for byte), 0 differ. `kma_sam_fixture.py` builds the unit-test values. `rgi` runs its tools with several
threads, where the order of KMA's records can differ; the oracle and the port use the single-thread order.

`rgi bwt -a bwa` (B17 WP29): `rgi_bwa_sam_oracle.py` compares the SAM (all but `@PG`) of `bwa` 0.7.17-r1188, run with
`BWT.py`'s command lines, with `BwaMapReadsToSam` on stress inputs (repeats, ambiguity codes, chimeric and long reads,
FASTA reads, unequal files, batches over 10,000,000 bases): 604 cases, 470 724 records; 596 cases identical. The other 8
(149 records: XS, XA / SA lists, choice among equally placed alignments) come from the chain container of `BwaMem.cs`
differing from bwa's B-tree; with `tools/review/oracles/B17/bwamem_kbtree.patch` all 604 are identical.
`rgi_bwt_oracle.py` with in-process mapping: 150 cases (54 171 records), SAM and 900 report files, 0 differ.

### 5.4 Deviations

| # | Item | Effect |
|---|------|--------|
| 1 | BLASTP only (protein) | RGI can also run DIAMOND (`-a DIAMOND`), whose bit scores differ slightly from BLASTP |
| 2 | PointFinder `-g` | ResFinder 4.7.3 writes the two text files, then stops with `KeyError: 'excluded'` (no JSON, no phenotypes); the full result is returned and the text equals ResFinder's |
| 4 | AMRFinderPlus | the organism tables, `stx.prot` and the database files are caller-supplied (`AmrOrganismData`); GFF files are read by `ReadAmrGff` (`-g`; contig and protein identifiers follow `--annotation_format`) |
| 7 | Read input, stale ConClave assignment (KMA defect 1) | when the stale buffer value is no template KMA writes outside its arrays; such a pair is skipped |
| 5 | RGI contig input, metagenomic mode | the library's own pre-trained models instead of Prodigal's 50 GPL-3.0 models, unless the caller passes them (`MetagenomicModels`); with Prodigal's models the output equals RGI's |
| 6 | RGI contig input | training input beyond 32 Mb is cut as by Prodigal, assuming 60 bases per FASTA line (`TrainRbsModel(..., fastaLineWidth)` for another width); a single contig of 32 Mb or more, which Prodigal refuses to predict, is predicted. DIAMOND and pyrodigal ORF finder options of RGI are not provided |
| 3 | PointFinder defects of ResFinder 4.7.3 (kept by default, `CorrectReferenceDefects` removes them) | the drug string of a "stop codon" section and every drug / PMID of a legacy table is joined character by character (`R, i, f, a, ...`); a required mutation counts only when it lies in a gene searched earlier; `-g` drops the "excluded" section |

## 6. Limitations

Databases and cut-offs are caller-supplied. In the JSON file database versions / commits are caller text or
`unknown`, the software record has no command line, random key suffixes are `;;2`, …, and where ResFinder's order
depends on Python's hash seed (phenotype column, panel rows) the order of first appearance is used. Not covered:
ResFinder's HTML output, KMA's other modes and presets (only ResFinder's two command lines), RGI's protein
knock-out / efflux meta-models; of RGI `bwt` the Bowtie2 aligner (GPL-3.0+; give its SAM). With `-a bwa`, chains of seeds with equal reference
positions (tandem repeats) can be ordered differently from bwa's B-tree, changing XS, XA / SA or which of equally good
alignments is reported (8 of 604 stress cases; fix prepared for `BwaMem.cs`). Also not covered: the database preparation (`card_annotation`, `wildcard_annotation`, `load`) and `rgi heatmap`.

## 7. Example

```csharp
var hits = MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contigs, resFinderGenes).ToList();
```

Tests: `MetagenomicsAnalyzer_FindAntibioticResistanceGenes_Tests`, `MetagenomicsAnalyzer_RgiModels_Tests`, `MetagenomicsAnalyzer_PointFinder_Tests`, `MetagenomicsAnalyzer_ReadResistance_Tests`, `MetagenomicsAnalyzer_AmrFinder_Tests`. Evidence:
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
10. Clausen PTLC, Aarestrup FM, Lund O. 2018. Rapid and precise alignment of raw reads against redundant databases with
    KMA. BMC Bioinformatics 19:307; source https://bitbucket.org/genomicepidemiology/kma tag 1.4.14.
