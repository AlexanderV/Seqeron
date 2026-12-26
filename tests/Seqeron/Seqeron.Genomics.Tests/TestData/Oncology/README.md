# Oracles of the oncology tests

The expected values of these files come from executing the original programs. Each generator runs from this directory and takes the path of the original as an argument; the output goes to a
work directory of your choice. `<work>` below is any empty directory outside the repository.

## Originals

| Program | Version | Source |
|---|---|---|
| STAR-Fusion | commit `b200123caed65bc861ec8d1028b88853ff554ce3` | https://github.com/STAR-Fusion/STAR-Fusion |
| FusionFilter (submodule of STAR-Fusion) | commit `acc3b31efca4e990d11001b58cb0151eb2184f09` | https://github.com/FusionFilter/FusionFilter |
| FusionAnnotator (submodule of STAR-Fusion) | commit `99f0118b9491a05971e78e750a892cf0d59ed214` | https://github.com/FusionAnnotator/FusionAnnotator |
| ctat-genome-lib-builder (submodule of STAR-Fusion) | commit `c1efb86081c35d49d37ee212ca7c95cd3fac5544` | https://github.com/TrinityCTAT/ctat-genome-lib-builder |
| `AnnotFilterRule.pm` (CTAT human library, Dec152026) | md5 `cdc56bb7237c33e40e3dd6a938d9bb80` | https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB/ |
| Arriba | v2.5.1, commit `02bfd7d359130f653bbdad8563bcf3d03ee4b029` | https://github.com/suhrig/arriba |
| `protein_domains_hg38_GRCh38_v2.5.1.gff3` | v2.5.1, `database/` of the release archive | https://github.com/suhrig/arriba/releases/tag/v2.5.1 |
| htslib | 1.22.1, `htslib-1.22.1.tar.bz2`, sha256 `3dfa6eeb71db719907fe3ef7c72cb2ec9965b20b58036547c858c89b58c342f7` | https://github.com/samtools/htslib/releases/tag/1.22.1 |
| hat-trie | 0.6.0, `v0.6.0.tar.gz`, sha256 `f3793fd46f07bdf3de67d719b602c84f66121d81aa02d9e6d53de03ae3444c80` | https://github.com/Tessil/hat-trie/releases/tag/v0.6.0 |
| AGFusion / pyensembl | 1.5.0 / 2.47.0 | PyPI |
| Biopython | 1.89 | PyPI |
| deconstructSigs | 1.9.0 | https://github.com/raerose01/deconstructSigs |
| SigProfilerExtractor / SigProfilerAssignment / sigProfilerPlotting | 1.6.1 / 1.1.6 / 1.6.0 | PyPI |
| SigProfilerMatrixGenerator | 1.6.0 | PyPI (needs `sigProfilerPlotting` 1.6.0 and `plotly`, which it imports) |
| MSA | `bin/run_NNLS.py` md5 `2022cc6487544166d9bba9d018c5aa80`, `bin/common_methods.py` md5 `668a244d87714e470ec03e484693ff86` | https://gitlab.com/s.senkin/MSA |
| sigminer | 2.4.1 | https://github.com/ShixiangWang/sigminer |

Last run: perl 5.38.2, g++ 13.3, python 3.13, R 4.3 on Linux x86-64.

## STAR-Fusion

    python3 gen_starfusion.py <STAR-Fusion> <FusionFilter> <AnnotFilterRule.pm> [cascade|support|order|merge|em ...]
    python3 gen_starfusion_table.py <STAR-Fusion> <FusionFilter> <AnnotFilterRule.pm> <work>/starfusion_table_oracle.tsv.gz
    python3 gen_starfusion_predict.py <STAR-Fusion> <FusionFilter> <ctat-genome-lib-builder> <AnnotFilterRule.pm> <work>/starfusion_predict_oracle.txt.gz 0 40
    python3 gen_starfusion_predict.py <STAR-Fusion> <FusionFilter> <ctat-genome-lib-builder> <AnnotFilterRule.pm> <work>/starfusion_chain_oracle.txt.gz 100 20 <FusionAnnotator>
    python3 gen_starfusion_output.py annotator <STAR-Fusion> <FusionAnnotator> <ctat-genome-lib-builder> <work>/starfusion_annotator_oracle.txt.gz
    python3 gen_starfusion_output.py coding <STAR-Fusion> <FusionAnnotator> <ctat-genome-lib-builder> <work>/starfusion_coding_effect_oracle.txt.gz
    python3 gen_starfusion_output.py eml4alk <STAR-Fusion> <FusionAnnotator> <ctat-genome-lib-builder> <work>/starfusion_eml4_alk_oracle.txt.gz

`gen_starfusion.py` runs the original Perl subs through the driver `starfusion_oracle.pl` and compares the result with the data lines in the C# classes
(`OncologyAnalyzer_DetectFusions_{Reference,MergeBlast,ReadAssignmentEm}_Tests.cs`); `print:<suite>` writes the lines instead. `gen_starfusion_table.py` runs the unmodified scripts one after another.

`gen_starfusion_predict.py` starts earlier: random genomes, GTF and `Chimeric.out.junction` go through the unmodified scripts in the order of the driver `STAR-Fusion`, from `STAR-Fusion.map_chimeric_reads_to_genes` to `filter_by_min_FFPM.pl`; the last two arguments are the first case and the number of cases.
It needs `samtools` (1.19.2 was used) and the Perl modules Set::IntervalTree (0.12), JSON::XS and Carp::Assert (`apt install samtools libset-intervaltree-perl libjson-xs-perl libcarp-assert-perl`). 40 cases take about 10 seconds, and two runs write the same bytes.

- Lines of a case: `CASE` (number, `-M`, `--no_remove_dups`, fragment total, `--max_promiscuity`, merge distance, `--min_FFPM`, `--min_junction_reads`, tolerance of spanning fragments, lines that the first script drops), the input `CONTIG`, `GTF`, `PAIR` (`blast_pairs.idx`), `SIM` (`trans.blast.align_coords`), `JUNC`,
  `ANNOT`, and the output `SPAN` (`gtf_to_gene_spans.pl`), `HITS` (genes of the two segments), `FAIL` (removed reads), `PRE` (preliminary candidates with dinucleotides and entropies), `HEAD` and `OUT` (final table), `SCORE` (`score_fusion`, from the stage files that `STAR-Fusion.filter -d` writes).
- Not run: BLAST; similar genes and similar regions are random input. The annotations are random input, too, unless the last argument names FusionAnnotator (`starfusion_chain_oracle.txt.gz`): then it writes them, from random tables in the lines `KEY` (`fusion_annot_lib`) and `BLAST` (`blast_pairs.dat`, in place of `PAIR`).
- Every fifth case has the older format with 14 or 15 columns. The first script takes 21 columns only, so the generator fills up the lines for it and takes the columns out again. Lines with 20 columns do not occur; the test makes them from the lines with 21.
- Output that depends on the random order of a Perl hash is put into a fixed order: the lines of `gtf_to_gene_spans.pl` into that of the annotation, candidates with equal score and breakpoints by gene, read names by name.
- `append_breakpoint_junction_info.pl` stops at a breakpoint less than 14 bases from the start of a contig; such a case is left out (1 of the 4 000 cases of the large comparison).
- Large comparison: write other cases over the stored file, e.g. `1000 250`, and run the tests `Oracle_*` of `OncologyAnalyzer_StarFusionPredict_Tests` (`Oracle_CoversTheBranchesOfTheScripts` counts the stored cases and fails then).

`gen_starfusion_output.py` runs the scripts after the filters on random genes and fusions; it also needs the Perl module DB_File. The optional last arguments are the first case and the number of cases (0 and 100). Two runs write the same bytes.

- `annotator`: `CASE` (number, `--max_neighbor_dist`, `--include_reciprocal`), the input `GTF`, `KEY` and `BLAST` (with header), and the output `NAME` (fusion, annotations; without the second field when FusionAnnotator cannot read the name).
- `coding`: `CASE` (number, with Pfam domains), the input `CONTIG`, `GTF`, `PFAM` (lines as of `hmmscan --domtblout`) and `FULL` (a table of fusions with its header, made by the generator), and the output `ABRIDGED` (`column_exclusions.pl`), `EFFECTHEAD` and `BEST` (`fusion_to_coding_region_effect.pl`: row, ten columns), `ALL` (the same with `--show_all`, sorted).
- `eml4alk`: one case with the lines of `coding`: eight exon fusions of *EML4* and *ALK* with the Ensembl 116 models of `eml4_alk_ensembl116_arriba_oracle.tsv.gz`. The sequence comes from https://rest.ensembl.org (GRCh38); every gene is a contig of its own, bases outside of the CDS are `N`.
- The original takes a random one of several equally good effects; the test accepts each of them. An isoform without a reading frame also costs the original the first isoform of the gene, a random one; the generator leaves such an isoform out when the gene has others.

## Arriba

    PFAM_GFF3=<protein_domains_hg38_GRCh38_v2.5.1.gff3> HTSLIB=<htslib-1.22.1> HAT_TRIE=<hat-trie-0.6.0> ./run_arriba_oracles.sh <arriba> <work> <oracle> ...

The script compiles the unmodified sources (`build_arriba.sh`, with `stub/` in place of the htslib headers; `pipeline` with the real htslib and hat-trie), runs the harness on the generated input and compares the text of the result with the
stored file. The seeds are in the script.

| Oracle | Stored file or test class | Generator, harness, post-processing |
|---|---|---|
| `low_entropy` | `arriba_low_entropy_oracle.tsv.gz` | `gen_le.py`, `harness_le.cpp` |
| `event_filters` | `arriba_event_filters_oracle.tsv.gz` | `gen8.py`, `harness8.cpp`, `combine.py` |
| `read_filters` | `arriba_read_filters_oracle.tsv.gz` | `gen9.py`, `harness9.cpp`, `combine9.py` |
| `coverage_stages` | `arriba_coverage_stages_oracle.tsv.gz` | `gen10.py`, `harness10.cpp`, `combine10.py` |
| `genomic_support` | `arriba_genomic_support_mismappers_oracle.tsv.gz` | `gen12.py`, `hand12.py`, `instr12.py`, `harness12.cpp`, `combine12.py` |
| `find_fusions` | `arriba_find_fusions_oracle.txt.gz` | `run17.sh`, `harness17.cpp`, `select17.py` |
| `chain` | `arriba_chain_oracle.txt.gz` | `run15.sh`, `harness15.cpp`, `select15.py` |
| `pipeline` | `arriba_pipeline_oracle.txt.gz` | `run18.sh`, `harness18.cpp`, `select18.py` |
| `output` | `arriba_output_oracle.txt.gz` | `run18.sh ... rows`, `harness18.cpp`, `select19.py` |
| `frames` | `OncologyAnalyzer_ArribaFrameOracle_Tests.cs` | `gen5.py`, `harness5.cpp`, `select5.py` |
| `biopython` | `OncologyAnalyzer_FusionBiopythonCrossCheck_Tests.cs` | `bio5.py` (Biopython, not Arriba) |
| `transcripts` | `fusion_transcripts_arriba_agfusion_oracle.tsv.gz` | `gen13.py`, `harness13.cpp`, `agf13.py`, `select13.py`, `combine13.py` |
| `strands` | `fusion_transcripts_strands_arriba_oracle.tsv.gz` | `gen13.py` with `STRANDS=1`, `harness13.cpp`, `combine13.py` |
| `pfam` | `arriba_protein_domains_pfam_oracle.tsv.gz` | `real13.py`, `domreal13.cpp`, `combine13.py` |
| `eml4_alk` | `eml4_alk_ensembl116_arriba_oracle.tsv.gz` | `real13.py`, `harness13.cpp`, `combine13.py` |

- `pfam` and `eml4_alk` read gene models and sequences from https://rest.ensembl.org, which serves the current release only. The stored files hold release 116; with a later release they differ.
- `chain` runs with a fixed address space layout (`setarch -R`), because Arriba orders genes and exons by their addresses in some places. The other harnesses do not depend on it, or order by id
  (`transcripts`: four maps of `output_fusions.cpp` are replaced by maps that are ordered by transcript id), or allocate ascending addresses (`find_fusions`, `pipeline`).
- `pipeline` runs the whole program, `main()` included, on files: random genomes, GTF, SAM, `Chimeric.out.sam`, blacklist, known fusions and structural variants, random command lines. Case 1000000 is the worked example of `docs/algorithms/Oncology/Fusion_Gene_Detection.md`; `from18 match` in the build directory prints the cases of `is_interesting_contig`, `from18 blacklist` the counts and the checksum of `matches_blacklist_item`, `from18 types` those of `get_fusion_type`, `from18 features` the test cases and the checksum of `parse_gtf_features`, `from18 domains < lines` what `load_protein_domains` reads from single lines.
- `output` is the same program with `rows` as last argument: lists of tags (`-t`) and protein domains (`-p`), the options `-X` and `-I`, and the lines of `fusions.tsv` and `fusions.discarded.tsv` (`ROW`, `DROW`). The cases from 2000000 on are made for these files; 3000000 is made by hand (`two_isoforms`: two isoforms of the 5' gene and no 3' isoform). The cases from 4000000 on have reads of 77 to 300 bases with more errors, transcripts above 3 Mb, transcript identifiers in two genes and `ref_gene_name`; the stored ones differed before F139 to F142 (4000060 symbols, 4000085 and 4001327 mismatch filter, 4001587 transcript above 3 Mb). The cases from 5000000 on have exons that occur twice, overlap or touch, versions of transcript identifiers, other names in the GTF file (`-G`) and irregular domain files; 6000000+n is case n with `-V 0`, no blacklist and one read whose number of mismatches is at the limit of `filter_mismatches`, where the 80-bit rounding decides (6000238). For 28 cases of `pipeline` the stored file holds only
  what `rows` adds; `ArribaPipelineOracle.cs` puts both together. The allocator of the harness leaves a gap between two blocks here, because `get_fusion_transcript_sequence` compares the iterators of two lists.
  Of the cases from 2000000 on only those are offered to `select19.py` in which the variant that is ordered by transcript id (see `transcripts`) writes the same lines as the unmodified program.
- `transcripts`: the section `C` has the cDNA that the same run of `agf13.py` gives (`FusionTranscript.cdna`); the pairs for which AGFusion ends in an error are left out of `A` and `C`.
- `strands` holds only cases and results; the genes, the genome and the domains are those of `fusion_transcripts_arriba_agfusion_oracle.tsv.gz`. The directions and the strand of the 5' gene are random, the strand of the 3' gene follows as in `predict_fusion_strands`. Where the strand is not
  that of the side of the breakpoint, the harness puts `...` on both sides of the junction, as `get_fusion_transcript_sequence` does for an event without split reads (the two differ only if no split read passed the filters, see `predict_transcript_start`).
- `find_fusions` and `pipeline` print the events in the order of Arriba's `unordered_map`, i.e. that of the C++ library of GCC.

The scripts for the results have an oracle of their own, which also runs the script of STAR-Fusion for single cells:

    python3 -I fusion_scripts_oracle.py <arriba>/scripts <STAR-Fusion> <work>/files 16 | gzip -9n > <work>/fusion_scripts_oracle.jsonl.gz

It needs `bash`, `awk` (mawk 1.3.4 was used), `samtools` (1.19.2) and `perl`, takes about ten seconds and writes one JSON object per case: `table` (`annotate_exon_numbers.sh`, `convert_fusions_to_vcf.sh`), `virus` (`quantify_virus_expression.sh`, without and with a BAM index), `reads`
(`extract_fusion-supporting_alignments.sh`) and `cells` (`util/sc/starF_partition_final_by_sc.pl`; its random order of cells and reads is replaced by a sorted one; key `abridged`: the same table through `util/column_exclusions.pl` with the columns that the driver leaves out). The last two arguments are the number of cases of each kind and the seed; two runs write the same bytes. The coordinates of `table` have three
digits, because `annotate_exon_numbers.sh` compares them as text.

AGFusion reads the lines of the stored whole runs with its own parser for Arriba:

    python3 -I arriba_rows_agfusion_oracle.py arriba_output_oracle.txt.gz <empty work directory> <work>/arriba_rows_agfusion_oracle.tsv.gz

It needs `agfusion` 1.5.0 and `pyensembl` 2.47.0, takes about ten seconds and is deterministic. AGFusion's lookup of protein domains is replaced by nothing (it needs its SQLite database); everything else is the installed package. The gene models are written again from the exons of the case, because pyensembl cannot read
transcripts with overlapping exons or with several contigs; they are left out, as are the cases with `-G`. The lines are explained at the start of the script. Read by `OncologyAnalyzer_ArribaEventTranscripts_Tests`.

## deconstructSigs

    Rscript deconstructsigs_oracle.R <deconstructSigs> <work>

It writes `deconstructsigs_signatures_cosmic_v2.tsv` and `deconstructsigs_whichsignatures_oracle.tsv` into `<work>`; it reads `../Cosmic/COSMIC_v3.4_SBS_GRCh37.txt`.

## SigProfilerExtractor

    pip download --no-deps SigProfilerExtractor==1.6.1 SigProfilerAssignment==1.1.6 sigProfilerPlotting==1.6.0    # unpack the three wheels into <site>
    python3 -I sigprofiler_selectrank_oracle.py <site> <work>/sigprofiler_selectrank_oracle.jsonl.gz 5 10 27 37 39 53 56 61 73 78 82 86 89 90 101 107 110 114 118 119 127 129 130 137 139 142 144 150 174 178 184 187 192 193 203 204 208 213 216 225 229 231 235 237 248 266 279 292 515 561 609 765 1013 1022 1153 1213 10191 20036 20052 20059 20061 20078 20092 20102

It runs the unmodified `sigProfilerExtractor()` on random matrices with numpy 2.5.3, scipy 1.18.1, scikit-learn 1.10.0 and pandas 3.0.5 (about a minute) and writes one JSON object per case: the
input, the factors `w` (rank, replicate, signature, channel) and `h` (rank, replicate, signature, sample), the last replicate matrix, the solution of every rank, the selected rank, and

- `spread`, per rank: the standard errors of `signatures` and `exposures` (what `*_SEM_Error.txt` prints with 3 digits) and `replicates`, the rows of `*_NMF_Convergence_Information.txt` before they
  are rounded. The last value of a row is the number of iterations of the stand-in for the factorisation. `samples` has one row per sample with the eight columns of `calculate_similarities`
  (`Total Mutations` to `Correlation`), `summary` the ten columns `Mean Sample L1%` to `Minimum Correlation` of `stabVsRError` without the percent signs; `null` stands for NaN;
- `choices`: rank and `P-value` column of `stabVsRError` for the defaults, `allow_stability_drop=True`, `exome=True`, and both (`null` if it raises). These are four calls on the tables of one
  run; for ten cases the whole program was run with each of the four settings and gave the same.

The header of the script lists what is replaced; PyTorch is not needed. The first 48 cases were chosen from the cases 0 to 299 so that every normalisation, with and without resampling, and every branch of the
rank choice occurs at least three times (as often as there are, if fewer). In the cases 515 to 1213 one of the two options changes the rank or the ranks that are compared. Case 10191 has eight signatures,
and its average stability has another second decimal when the eight values are added from left to right. Cases in which two signatures have the same number of mutations were left out: `np.argsort` does not define their order. The cases from 20000 on use `clustering_distance="correlation"` (`distance` in the
JSON object). Any other case numbers or ranges (`300:900`) can be given.

    python3 -I sigprofiler_nndsvd_oracle.py <site> <work>/sigprofiler_nndsvd_oracle.jsonl.gz 1 7 11 13 18 31 37 38 46 47 52 53 68 79 80 96 98 131 144 191

It runs `NMF._initialise_wh` and `Nndsvd.initialize` alone: matrix `v`, `rank`, and `starts` with W and H for each of the four `nmf_init` values that use the singular value decomposition. `floor` tells whether the
matrix is raised to 1e-4 like the replicates. Matrices for which rounding noise decides in the reference (equal products of norms, rank below the number of components, a channel without mutations) are not stored.

    python3 -I sigprofiler_assignment_oracle.py <site> ../Cosmic/COSMIC_v3.4_SBS_GRCh37.txt <work>/sigprofiler_assignment_oracle.jsonl.gz 100 143 155 167 210 232 307 362 620 690 734 882 967 1075 1169 1267 1416 1503 1516 1527 1552 1605 1640 1687 1706 1730 1743 1757 1773 1949 2053 2147 2196 2292 2333 2354 2428 2639 2699 2709 2794 2886 2891 2970

It runs the unmodified `spa_analyze()` of SigProfilerAssignment with `decompose_fit_option` and `denovo_refit_option`, as `sigProfilerExtractor()` does after the extraction, on random mixtures of COSMIC or artificial
signatures (3 000 cases take 7 minutes). A case has the `references` (COSMIC names, or the weights by channel), the signatures `denovo` (weights times 1e5), the samples `v`, the `options`, and

- `compositions`, per de-novo signature: what `add_remove_signatures` returned (exposures by position in the references after the exclusion; `cosine4` is the similarity it had with four signatures);
- `decomposition`: the result of `signature_decomposition`; `global` and `novel` are the signatures of the last refit;
- `exposures` and `fits`: activities and `calculate_similarities` of the refit to the de-novo signatures and of the refit to `global` and `novel`.

`error` is set when the program stops (no channel in common, no signature to add, a negative exposure); such cases are not stored. The stored cases were chosen so that every option, size of a composition and special
value occurs at least five times; in 100, 167, 307 and 362 the penalty for the mouse genome changes the result. From case 5000 on all totals end in .5, where the program often stops. Cases in which the order of a Python `set` decides between two trials with equal errors were left out.

    python3 -I sigprofiler_assignment_oracle.py <site> ../Cosmic/COSMIC_v3.4_SBS_GRCh37.txt <work>/sigprofiler_assignment_classes_oracle.jsonl.gz subgroups channels 10200 10420 10510 10530 10630 10221 10401 10411 10611 10651 10322 10332 10502 10672 10293 10403 10613 10673 10094 10154 10284 10444 10494 10125 10325 10355 10485 10495 10016 10046 10286 10616 10626 10247 10277 10367 10597 10088 10158 10308 10628 10249 10299 10549 10589

The cases from 10000 on have other channels than SBS-96, by the last digit of the number: 0 SBS96, 1 DBS78, 2 ID83, 3 CNV48, 4 SV32, 5 SBS1536 with 96-channel references, 6 SBS1536, 7 SBS1536 with `collapse_to_SBS96=False`,
8 SBS288 with 96-channel references, 9 SBS288 not collapsed. All signatures are artificial; `references`, `denovo` and `v` have the non-zero values by channel. `extracted` is the run after an extraction, `cosmic` the run with
`cosmic_fit_option`; each has `exposures`, `fits`, `signatures` and `probabilities` per refit, and `mutations`, the rows of the files per mutation (sample, contig, position, probabilities) for the `variants` of a case.
`exclude` has the subgroups that were excluded. `cosmic_collapse` is the value of `collapse_to_SBS96` for the second run, which stops for most classes unless it is false.
The line `subgroups` (case -1) has, for each subgroup, the names out of `SBS1` to `SBS120d` (also `DBS` and `ID`) that the program left out; the line `channels` (case -2) has the labels of every class.

## SigProfilerMatrixGenerator

    pip download --no-deps SigProfilerMatrixGenerator==1.6.0 sigProfilerPlotting==1.6.0 plotly   # unpack the wheels into <site>
    python3 -I sigprofiler_sbs96_oracle.py <site> <work>/sigprofiler_sbs96_oracle.txt.gz 0 1200

It runs the unmodified `convert_input_to_simple_files.convertVCF`, `MutationMatrixGenerator.catalogue_generator_single` and
`MutationMatrixGenerator.matrix_generator` on random variants (about 40 seconds for 1 200 cases, two runs write the same bytes) and writes one block per case:
the reference contigs (`REF`), the input variants in input order (`VAR`), `total_analyzed` (`ANALYZED`), `skipped_count` (`SKIPPED`), the skips per logged message
(`WHY`), the non-zero channels of the SBS96 matrix (`CAT`) and of the SBS1536 matrix (`PENTA`), and the substitutions with their channel out of the
`seqinfo` files (`SEQ`; missing in the one case in which the original stops when it writes them). The arguments after the output file are the first case and the number of cases.

- Replaced: the installed reference genome. The tool reads one byte per base from `references/chromosomes/tsb/<genome>/<chrom>.txt` (transcription class × base);
  the script writes such files for random short contigs, so the 3 GB download and the md5 check of `SigProfilerMatrixGeneratorFunc` are not needed — that function
  is therefore not called, the three steps are called one after the other as it calls them. The block of its source that defines `tsb_ref`, `bias_sort` and the
  6144 row labels sits inside the function and is `exec`'d verbatim out of the installed file.
- Every third case (`CASE n ADJ`) has substitutions at adjacent positions, so the doublet branch of `catalogue_generator_single` runs as well; its log messages and
  its `skipped_count` cannot be told apart from those of the substitution branch, so those cases carry no `SKIPPED` and no `WHY`.
- Left out: cases in which every substitution of the input is rejected by the allele checks. `convertVCF` then raises `UnboundLocalError`, because it closes the
  per-chromosome files it never opened (defect of the original, version 1.6.0).
- The chromosome names come from the GRCh37 manifest of `reference_genome_manager.CHECKSUMS`; `ZZ` is a contig the genome does not have.

## MSA

    python3 -I msa_bootstrap_oracle.py <MSA>/bin <work>/msa_bootstrap_oracle.jsonl.gz 0 240

It runs the unmodified `attribute_at_thresholds()` and `bootstrap_attributions()` of `run_NNLS.py` (needs `run_NNLS.py` and `common_methods.py`, numpy, scipy, pandas) on random catalogs with every `--bootstrap_method`;
the header of the script lists the keys of a case and what is replaced. The streams PCG64 and PCG64DXSM are not options of MSA: the same functions run with a `Generator` in place of `np.random`.
Two runs write the same bytes. The arguments after the output file are the first case and the number of cases; 240 cases take about 3 seconds.

## sigminer

    R_LIBS=<library> Rscript sigminer_fits_oracle.R <sigminer> ../Cosmic/COSMIC_v3.4_SBS_GRCh37.txt <work>/sigminer_fits_oracle.txt 0 200 1005 1089 1190 1201 1643 9001 9002 9003    # then: gzip -n -9

`<library>` holds the packages nnls (1.6) and quadprog (1.5-8). The script runs `sig_fit()` and `sig_fit_bootstrap()` of the unmodified sources with the methods QP, NNLS, likelihood and lrt; its header lists the replaced helper
functions and the lines of a case. `round` returns its argument, so the stored exposures have all digits. The cases after the 200 first ones reach rare branches: another round of the stepwise search (1005, 9001), 12 and 13 present signatures (1201, 1089), a set with a member to spare (1190), signatures without weight (1643, 9002, 9003).
Two kinds of lines come from a changed sigminer: `LOOP` (other similarity limits of `auto_reduce`) and `EXACT` (costs of the stepwise search rounded to 9 decimals).

## The whole chain of the signature units

    R_LIBS=<library> python3 -I signature_chain_oracle.py <SigProfilerMatrixGenerator site> <SigProfilerExtractor site> <MSA>/bin <deconstructSigs> <sigminer> <work>/signature_chain_oracle.jsonl.gz 0 12

The two sites are the ones of the two SigProfiler sections above, `<library>` the one of the sigminer section (the R part runs through `signature_chain_oracle.R`, which needs
nnls and quadprog). It runs the originals of every step of the chain one after the other on the same input, in this order, and writes one JSON object per case (12 cases take about a minute; two runs write the same content — the gzip header keeps the name of the output file, so the bytes differ when it is written under another name):

1. `convertVCF`, `catalogue_generator_single` and `matrix_generator` of SigProfilerMatrixGenerator 1.6.0 turn the variants of every sample into its SBS96 catalog (through `sigprofiler_sbs96_oracle.py`, which the script imports, so the reference files are made the same way).
2. `getTriContextFraction(..., "exome2genome")` of deconstructSigs 1.9.0 normalises the catalog of sample 0.
3. `sigProfilerExtractor()` 1.6.1 extracts the signatures of every candidate rank and selects one (through `sigprofiler_selectrank_oracle.py`, for its stand-ins and its NMF factors).
4. `cos_sim` of SigProfilerExtractor labels every signature of the selected rank with the closest of five COSMIC v3.4 signatures (SBS1, SBS2, SBS5, SBS13, SBS10a of `../Cosmic/COSMIC_v3.4_SBS_GRCh37.txt`).
5. scipy `nnls` and `sig_fit(method = "QP")` of sigminer 2.4.1 refit the catalog of sample 0 to those five signatures.
6. `bootstrap_attributions()` of MSA with `--bootstrap_method binomial` and the seeds of `run_NNLS.py --seed` resamples and refits that catalog; `numpy.percentile` gives the 2.5 % and 97.5 % bounds.
7. The presence rule of deconstructSigs (`weights / sum`, `weights[weights < 0.06] <- 0`) on the exposures of step 5 names the signatures that are present.

- Keys of a case: `case`, `reference` (contig → bases), `variants` (per sample, `"contig position ref alt"` in input order), `catalog` (per sample, the 96 counts in file order), `analyzed`
  (`total_analyzed` per sample), `channels`, `norm` (step 2), `names` and the steps `w` (the NMF factors per rank, run and signature), `ranks` (signatures, exposures, stabilities, `L2_Norm_%`,
  `Stability`, `avgStability`, `Matrix Frobenius%` of every rank), `fits` (per rank: the statistics of every sample that go to `*_Samples_stats.txt` and their summary in `All_solutions_stat.csv`), `solution`, `unstable`, `p`, `match`, `nnls`, `qp`, `boot`, `ci`, `present`, plus `min`, `max`, `runs`, `seed`, `replicates`.
- A sample of a case is a variant list of its own over the contigs of the case; the two mutational processes of a case (a preferred substitution each) are mixed per sample, so that the
  extraction has something to find. About 5 % of the variants are ones the original rejects (an indel, a two-base allele, a lower-case base).
- Cases in which the rank walk of `stabVsRError` leaves its list with an `IndexError` are left out (none of the 12 stored ones); a case without a stable rank is marked `unstable`, and the
  library then returns the smallest candidate rank (declared deviation F39).

## NumPy and R random numbers

    python3 -I numpy_random_oracle.py <work>/numpy_random_oracle.txt

NumPy 2.5.3 and R 4.3.3 (`Rscript` must be on the path): bounded integers, `choice`, `shuffle` and generator states, for `Unit/Core/NumPyRandom_Tests.cs`.
