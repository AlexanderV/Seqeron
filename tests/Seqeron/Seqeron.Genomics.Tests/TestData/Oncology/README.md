# Oracles of the oncology tests

The expected values of these files come from executing the original programs. Each generator runs from this directory and takes the path of the original as an argument; the output goes to a
work directory of your choice. `<work>` below is any empty directory outside the repository.

## Originals

| Program | Version | Source |
|---|---|---|
| STAR-Fusion | commit `b200123caed65bc861ec8d1028b88853ff554ce3` | https://github.com/STAR-Fusion/STAR-Fusion |
| FusionFilter (submodule of STAR-Fusion) | commit `acc3b31efca4e990d11001b58cb0151eb2184f09` | https://github.com/FusionFilter/FusionFilter |
| `AnnotFilterRule.pm` (CTAT human library, Dec152026) | md5 `cdc56bb7237c33e40e3dd6a938d9bb80` | https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB/ |
| Arriba | v2.5.1, commit `02bfd7d359130f653bbdad8563bcf3d03ee4b029` | https://github.com/suhrig/arriba |
| `protein_domains_hg38_GRCh38_v2.5.1.gff3` | v2.5.1, `database/` of the release archive | https://github.com/suhrig/arriba/releases/tag/v2.5.1 |
| htslib | 1.22.1, `htslib-1.22.1.tar.bz2`, sha256 `3dfa6eeb71db719907fe3ef7c72cb2ec9965b20b58036547c858c89b58c342f7` | https://github.com/samtools/htslib/releases/tag/1.22.1 |
| hat-trie | 0.6.0, `v0.6.0.tar.gz`, sha256 `f3793fd46f07bdf3de67d719b602c84f66121d81aa02d9e6d53de03ae3444c80` | https://github.com/Tessil/hat-trie/releases/tag/v0.6.0 |
| AGFusion / pyensembl | 1.5.0 / 2.47.0 | PyPI |
| Biopython | 1.89 | PyPI |
| deconstructSigs | 1.9.0 | https://github.com/raerose01/deconstructSigs |

Last run: perl 5.38.2, g++ 13.3, python 3.13, R 4.3 on Linux x86-64.

## STAR-Fusion

    python3 gen_starfusion.py <STAR-Fusion> <FusionFilter> <AnnotFilterRule.pm> [cascade|support|order|merge|em ...]
    python3 gen_starfusion_table.py <STAR-Fusion> <FusionFilter> <AnnotFilterRule.pm> <work>/starfusion_table_oracle.tsv.gz

`gen_starfusion.py` runs the original Perl subs through the driver `starfusion_oracle.pl` and compares the result with the data lines in the C# classes
(`OncologyAnalyzer_DetectFusions_{Reference,MergeBlast,ReadAssignmentEm}_Tests.cs`); `print:<suite>` writes the lines instead. `gen_starfusion_table.py` runs the unmodified scripts one after another.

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
| `pfam` | `arriba_protein_domains_pfam_oracle.tsv.gz` | `real13.py`, `domreal13.cpp`, `combine13.py` |
| `eml4_alk` | `eml4_alk_ensembl116_arriba_oracle.tsv.gz` | `real13.py`, `harness13.cpp`, `combine13.py` |

- `pfam` and `eml4_alk` read gene models and sequences from https://rest.ensembl.org, which serves the current release only. The stored files hold release 116; with a later release they differ.
- `chain` runs with a fixed address space layout (`setarch -R`), because Arriba orders genes and exons by their addresses in some places. The other harnesses do not depend on it, or order by id
  (`transcripts`: four maps of `output_fusions.cpp` are replaced by maps that are ordered by transcript id), or allocate ascending addresses (`find_fusions`, `pipeline`).
- `pipeline` runs the whole program, `main()` included, on files: random genomes, GTF, SAM, `Chimeric.out.sam`, blacklist, known fusions and structural variants, random command lines. Case 1000000 is the worked example of `docs/algorithms/Oncology/Fusion_Gene_Detection.md`; `from18 match` in the build directory prints the cases of `is_interesting_contig`, `from18 types` those of `get_fusion_type`.
- `output` is the same program with `rows` as last argument: lists of tags (`-t`) and protein domains (`-p`), the options `-X` and `-I`, and the lines of `fusions.tsv` and `fusions.discarded.tsv` (`ROW`, `DROW`). The cases from 2000000 on are made for these files. For 28 cases of `pipeline` the stored file holds only
  what `rows` adds; `ArribaPipelineOracle.cs` puts both together. The allocator of the harness leaves a gap between two blocks here, because `get_fusion_transcript_sequence` compares the iterators of two lists.
  Of the cases from 2000000 on only those are offered to `select19.py` in which the variant that is ordered by transcript id (see `transcripts`) writes the same lines as the unmodified program.
- `find_fusions` and `pipeline` print the events in the order of Arriba's `unordered_map`, i.e. that of the C++ library of GCC.

## deconstructSigs

    Rscript deconstructsigs_oracle.R <deconstructSigs> <work>

It writes `deconstructsigs_signatures_cosmic_v2.tsv` and `deconstructsigs_whichsignatures_oracle.tsv` into `<work>`; it reads `../Cosmic/COSMIC_v3.4_SBS_GRCh37.txt`.
