# Evidence Artifact: EPIGEN-BISULF-001

**Test Unit ID:** EPIGEN-BISULF-001
**Algorithm:** Bisulfite Sequencing Analysis (in-silico conversion, methylation calling, profile aggregation)
**Date Collected:** 2026-06-13

---

## Online Sources

### Frommer et al. (1992) — Original bisulfite genomic sequencing protocol

**URL:** https://pubmed.ncbi.nlm.nih.gov/1542678/ (DOI https://doi.org/10.1073/pnas.89.5.1827)
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed primary paper, PNAS)
**Retrieved how:** WebSearch `Frommer 1992 PNAS "genomic sequencing protocol that yields a positive display of 5-methylcytosine"`, then WebFetch of the PubMed abstract page.

**Key Extracted Points:**

1. **Conversion chemistry:** The method uses "bisulfite-induced modification of genomic DNA, under conditions whereby cytosine is converted to uracil, but 5-methylcytosine remains nonreactive" (abstract, verbatim).
2. **Read-out base:** Uracil reads/amplifies as thymine; 5-methylcytosine reads as cytosine. The protocol "yields a positive display of 5-methylcytosine residues" — i.e. a remaining C marks methylation.
3. **Single-strand / strand-specific:** the protocol yields "strand-specific sequences of individual molecules"; conversion is applied to one strand at a time (top or bottom), each treated independently.

### Krueger & Andrews (2011) — Bismark methylation caller (peer-reviewed)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC3102221/ (DOI https://doi.org/10.1093/bioinformatics/btr167)
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed) / 3 (reference implementation)
**Retrieved how:** WebFetch of the PMC full-text page.

**Key Extracted Points:**

1. **Methylation call rule:** "The methylation state of positions involving cytosines is determined by comparing the read sequence with the corresponding genomic sequence." A cytosine in the read at a reference-C position indicates methylation (protected from conversion); a thymine at that position indicates an unmethylated cytosine (converted).
2. **Context discrimination:** Bismark discriminates between cytosines in CpG, CHG and CHH context.

### Bismark User Guide (v0.15.0) — methylation extraction percentage formula and call symbols

**URL:** https://www.bioinformatics.babraham.ac.uk/projects/bismark/Bismark_User_Guide_v0.15.0.pdf
**Accessed:** 2026-06-13
**Authority rank:** 3 (reference-implementation documentation)
**Retrieved how:** WebSearch `Bismark methylation extraction percentage methylation 100 * count_methylated / (count_methylated + count_unmethylated)`, then WebFetch of the user-guide PDF.

**Key Extracted Points:**

1. **Percentage methylation formula (verbatim):** "methylation percentage = 100 * count methylated / (count methylated + count unmethylated)". Expressed as a fraction in [0,1] this is `methylated / (methylated + unmethylated)`.
2. **Call symbols:** `z/Z` = CpG (unmethylated/methylated), `x/X` = CHG, `h/H` = CHH; lowercase = unmethylated, uppercase = methylated.
3. **Per-context calculation:** "The percentage methylation is calculated individually for each context following the equation: % methylation (context) = 100 * methylated Cs (context) / (methylated Cs (context) + unmethylated Cs (context))" (Bismark methylation-extractor documentation, retrieved via WebSearch of the babraham bismark page).

### Schultz et al. (2012) — Weighted methylation level

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC6686912/ (cites Schultz et al. 2012, Trends Genet. 28:583–585)
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed methods note; verified through a PMC article quoting it verbatim)
**Retrieved how:** WebSearch `Schultz 2012 "weighted methylation level"`, then WebFetch of PMC6686912.

**Key Extracted Points:**

1. **Weighted methylation level (verbatim quote of the definition):** "Weighted DNA methylation was calculated for CG sites by dividing the total number of aligned methylated reads by the total number of methylated plus unmethylated reads" (Schultz et al. 2012). For a per-site fraction f = methylated/coverage, this equals Σ(f·coverage) / Σ(coverage) over the context's sites.

### Campaign review B15 (2026-12-23) — sources opened and executed

All run unmodified; fixtures under `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics/`.

1. **Bismark v0.24.2 `bismark`, sub `methylation_call`** (raw.githubusercontent.com/FelixKrueger/Bismark/v0.24.2/bismark; Perl). `CT` branch (original top strand): read = genomic at a `C` → methylated (`Z`/`X`/`H` by downstream context), read `T` at a genomic `C` → unmethylated (`z`/`x`/`h`), any other mismatch `.`, `N` in the context `U`/`u`; `GA` branch (original bottom): forward `G` kept → methylated, `A` → unmethylated, context from the one/two upstream bases. Run on 300 random genomes (30–120 nt, 3 % N) × 1–12 simulated reads (CT and GA, methylated fraction 0–1, 2 % substitution + 2 % N noise), aggregated per (position, strand): `bismark_bisulfite_oracle.tsv` (16,364 calls). C# = Perl for every (position, strand, type, methylated, coverage).
2. **Bismark v0.24.2 `coverage2cytosine`, `--merge_CpG` / `--discordance`** (Perl, `combine_CpGs_to_single_CG_entity`): top (+, at C) and bottom (−, at C+1) lines of each CpG are pooled (`m1+m2`, `u1+u2`), written only if pooled coverage > 0; with `--discordance D` a pair whose two strands are both measured and whose percentages (sprintf `%.6f`) differ by more than D is written to `discordant_CpG_evidence.cov` instead. Run on 60 random genomes with random strand counts (incl. missing strands, zero-coverage lines, D ∈ {none,10,25,50}): `bismark_merge_oracle.tsv` (merged lines + 106 discordant pairs). C# = Perl.
3. **methylpy 1.4.7 `methylpy/call_mc_se.py`, `calculate_non_conversion_rate`** (PyPI sdist; function executed verbatim in Python on synthetic allc files): non-conversion = Σ `mc` / Σ `total` over the control chromosome or `chrom:start-end` range. 10 control sets in `methylpy_non_conversion_oracle.tsv`; C# `EstimateNonConversionRate` = methylpy to 1e-15.
4. **Schultz et al. 2012** (PMC3523709, full text): "In the case of CG sites, it is generally safe to combine the read counts from both strands (i.e., count the symmetric sites as one unit)"; Box 1: "the estimated non-conversion rate can be subtracted from the mean or weighted methylation levels"; the binomial test background is the bisulfite non-conversion rate.
5. **methylKit** `unite(destrand=TRUE)` documentation (search snippets only): merges both strands of a CpG, intended for CpG only.
6. **Not obtainable/not opened:** cgmaptools `mergestrand` (script not found at raw.githubusercontent.com), the Bismark user guide text on lambda conversion efficiency (master branch is now a Rust rewrite without the old docs path; v0.15.0 PDF cited in the original evidence).

Test derivations: scipy `binom.ppf([5e-5, 0.99995], 20000, p)` = [148, 257] (p = 0.01), [1837, 2167] (p = 0.1); at n = 7000, p = 0.02 / n = [0.01386, 0.02686].

---

## Documented Corner Cases and Failure Modes

### From Frommer et al. (1992)

1. **Non-cytosine bases:** A, G, T are unaffected by bisulfite — only cytosines (5mC stays C, unmethylated C → U→T). Implementation must leave non-C bases unchanged.
2. **Strand specificity:** Conversion operates on a single strand; the complementary strand is a separate molecule. Converting the supplied sequence only (no reverse-complement merge) is the correct top-strand behavior.

### From Bismark User Guide / Krueger & Andrews (2011)

1. **Site with zero coverage:** a cytosine seen by no read has no defined methylation percentage (denominator 0) — such sites are not reported / excluded from percentage.
2. **Reads outside reference / past end:** read bases that fall outside the reference are ignored; a CpG needs both C and G present (last reference base cannot start a CpG).
3. **Reference C that is neither C nor T in a read** (e.g. A/G mismatch): not a valid bisulfite call — neither methylated nor unmethylated; excluded from the count.

---

## Test Datasets

### Dataset: Worked bisulfite conversion (derived from Frommer 1992 chemistry)

**Source:** Frommer et al. (1992) PNAS 89:1827–1831 — conversion rule applied by hand.

| Parameter | Value |
|-----------|-------|
| Input sequence | `ACGTCGAA` (cytosines at index 1 and 4) |
| Methylated positions | `{1}` (the CpG C at index 1 protected) |
| Expected output | `ACGTTGAA` — C@1 protected stays `C`; C@4 unmethylated → `T`; non-C bases unchanged |

### Dataset: Methylation calling from reads (Bismark rule)

**Source:** Bismark User Guide v0.15.0 — `% = 100 * meth / (meth+unmeth)`.

| Parameter | Value |
|-----------|-------|
| Reference | `ACGTACGT` (CpG sites at index 1 and 5) |
| Reads at CpG index 1 | one read with `C` (methylated), one with `T` (unmethylated) |
| Expected level @1 | 1/2 = 0.5, coverage 2 |
| Read at CpG index 5 | one read with `T` (unmethylated) |
| Expected level @5 | 0/1 = 0.0, coverage 1 |

### Dataset: Weighted methylation profile (Schultz 2012)

**Source:** Schultz et al. (2012) Trends Genet. 28:583–585.

| Parameter | Value |
|-----------|-------|
| Site A | CpG, level 1.0, coverage 10 → 10 meth / 10 total |
| Site B | CpG, level 0.0, coverage 30 → 0 meth / 30 total |
| Weighted CpG methylation | (1.0·10 + 0.0·30) / (10+30) = 10/40 = 0.25 |
| Unweighted mean (for contrast) | (1.0 + 0.0)/2 = 0.5 |

---

## Assumptions

1. **ASSUMPTION: Coordinate base** — Positions are 0-based offsets into the supplied sequence (matches sibling `FindCpGSites`/`FindMethylationSites`). Frommer/Bismark are silent on the internal index base; this is an API convention, not correctness-affecting for the values.
2. **ASSUMPTION: One strand per conversion call** — `SimulateBisulfiteConversion` converts one strand (top by default; bottom G→A with `reverseStrand`) and does not synthesize the complementary strand. Justified by Frommer's strand-specific protocol (each strand is a separate molecule); merging two strands of a CpG after calling is `MergeStrands` (Bismark `--merge_CpG`).

---

## Recommendations for Test Coverage

1. **MUST Test:** Unmethylated C → T, methylated C protected, non-C unchanged on a known sequence — Evidence: Frommer 1992 (cytosine→uracil→thymine; 5mC nonreactive).
2. **MUST Test:** Methylation level from reads = meth/(meth+unmeth) at each CpG; coverage = total valid calls; zero-coverage sites excluded — Evidence: Bismark formula `100*meth/(meth+unmeth)`.
3. **MUST Test:** Profile per-context weighted level = Σ(level·coverage)/Σ(coverage) (Schultz) with a worked example giving 0.25 ≠ unweighted 0.5 — Evidence: Schultz 2012.
4. **SHOULD Test:** Empty/null sequence → empty result; lowercase handling; T at CpG counts as unmethylated — Rationale: documented failure modes.
5. **COULD Test:** Reads extending past reference end are ignored; reference A/G at the read position not counted — Rationale: Bismark read-boundary handling.

---

## References

1. Frommer M, McDonald LE, Millar DS, Collis CM, Watt F, Grigg GW, Molloy PL, Paul CL (1992). A genomic sequencing protocol that yields a positive display of 5-methylcytosine residues in individual DNA strands. Proc Natl Acad Sci USA 89(5):1827–1831. https://doi.org/10.1073/pnas.89.5.1827
2. Krueger F, Andrews SR (2011). Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. Bioinformatics 27(11):1571–1572. https://doi.org/10.1093/bioinformatics/btr167
3. Babraham Bioinformatics. Bismark Bisulfite Mapper – User Guide v0.15.0 (2016). https://www.bioinformatics.babraham.ac.uk/projects/bismark/Bismark_User_Guide_v0.15.0.pdf
4. Schultz MD, Schmitz RJ, Ecker JR (2012). 'Leveling' the playing field for analyses of single-base resolution DNA methylomes. Trends Genet. 28(12):583–585. https://doi.org/10.1016/j.tig.2012.10.012

## Audit A16 + A18 (B15)

- Bismark v0.24.2 `bismark_methylation_extractor` (raw.githubusercontent.com/FelixKrueger/Bismark/v0.24.2): `--ignore*` trimming, `--no_overlap`
  (default for paired-end), `M-bias.txt`. Run as oracle with only its progress `sleep` calls removed; XM strings from the unmodified
  `methylation_call`. 240 cases / 8251 calls, all equal.
- methylKit `src/methCall.cpp` `processBismarkAln`: a base below `minqual` is not counted.
- Over-conversion: Frommer et al. 1992 (PNAS 89:1827) and Clark et al. 1994 (NAR 22:2990). Only search snippets of Clark 1994 were seen
  (conversion conditions under which 5mC is non-reactive); no over-conversion rate was taken from either, so it is a caller parameter
  with default 0.

## Audit A17 (B15) — read alignment

- Bismark v0.24.2 `bismark` (raw.githubusercontent.com/FelixKrueger/Bismark/v0.24.2/bismark) and `bismark_genome_preparation`: read C->T / G->A conversion, four strand instances (idx0 OT, idx1 OB, idx2 CTOT, idx3 CTOB; directional 0-1, non-directional 0-3, PBAT 2-3), bowtie2 options (`--score_min L,0,-0.2 --ignore-quals`, default `--sensitive`, rdg/rfg 5,3), `check_results_single_end` decision rule, chromosome-end extraction failure, `calc_mapq`, `methylation_call` on the read-aligned string. Run as oracle with bowtie2 2.5.2 (apt) and samtools 1.19.2; the only instrument change is two extra SAM tags (`ZA:Z` alignment score, `ZB:Z` second-best) so that AS / XS can be compared; `bismark_methylation_extractor` without its `sleep` calls.
- 714 simulated reads (seed fixed; two chromosomes, 50 kb, repeats, mutated copies, gapped reads, reads at chromosome ends): C# equals Bismark for every read in the three modes (nd 389 unique / 79 ambiguous / 243 unaligned / 3 context-unavailable; d 263/49/400/2; pbat 128/30/553/3) and per-cytosine calls are identical (0 differences). The committed corpus is a 300-read subset with the oracle TSVs.
- The Bowtie 2 engine is the library's own port (`SequenceAssembler.AlignRead`), itself validated against bowtie2 (B10); no alignment algorithm is re-implemented here.
- Network: only raw.githubusercontent.com and PyPI/apt were used; no personal data was sent.

## Audit R2-A5 (B15) — paired-end, local and Bismark options

- Bismark v0.24.2 `bismark` (raw.githubusercontent.com/FelixKrueger/Bismark/v0.24.2/bismark) opened for `check_results_paired_end`, the paired `calc_mapq` (sum of both mates' `score_min`), the local MAPQ table, `--non_bs_mm` (XA/XB), `--ambig_bam` (first / strictly better ambiguous record), `--un`/`--ambiguous` routing, `--phred64-quals`, and the paired context extraction (mate 1 `pos-2 > 0`, mate 2 `>= 0` for bottom-strand fragments). Run as oracle (Perl, bowtie2 2.5.2, samtools) with only SAM tags added (ZA/ZB/ZC/ZD = AS, second best, mates' AS) and the extractor without its `sleep` calls.
- Oracle data: `bismark_pairs_*` (359 pairs x nd/d/pb; alignment and calls incl. trimming and `--include_overlap`), `bismark_local_*` (single-end `--local`, 300 reads), `bismark_pairs_local_*`, `bismark_options_oracle.tsv` (`--un`, XA/XB, ambig BAM records, phred64). Sources of the data: `bismark_pairs_simulate.py`.
- C# equals Bismark: pairs 236/166/70 unique, 29/21/8 ambiguous (nd/d/pb); local single 210/144/91; local pairs 271/191/97; gapped mates in the extractor, 0 differences.
- Network: raw.githubusercontent.com and PyPI only; no personal data sent.

### Audit R3-A5 (B15) — Bismark stages after the aligner, sources opened and executed

All four are the Perl scripts of Bismark v0.24.2 (raw.githubusercontent.com/FelixKrueger/Bismark/v0.24.2/), run unmodified as black boxes on synthetic inputs (only the progress `sleep` calls replaced by a no-op); alignments by the patched `bismark` of A17 with bowtie2 2.5.2 and samtools. Driver: `tools/review/oracles/B15/bismark_postalign_oracle.py`; reads / genome simulator: `TestData/Epigenetics/bismark_postalign_simulate.py` (seed 20261227 / 20261228).

1. **`deduplicate_bismark`** (`-s`, `-p`, `--barcode`): key = Bismark strand + chromosome + start (OT, CTOB) / end = POS-1 + sum of M, D, N (CTOT, OB); paired key = start of mate 1 / end of mate 2 (OT, CTOB), end of mate 1 / start of mate 2 (CTOT, OB); the first alignment of a key is kept; report counts with `%.2f`. Oracle `bismark_postalign_dedup_oracle.tsv` (SE 256 reads, PE 201 pairs, directional and non-directional, barcode 0/1): e.g. SE directional 105 analysed / 41 removed / 19 positions / 64 left; SE non-directional 236 / 93 / 43 / 143.
2. **`bismark` XM tags and `filter_non_conversion`**: H/X methylated and h/x unmethylated non-CG calls; threshold, `--consecutive` (z resets), `--percentage_cutoff` with `%.1f` rounding and `--minimum_count`; pairs fail when either mate fails. Oracles `bismark_postalign_xm_oracle.tsv`, `bismark_postalign_filter_oracle.tsv` (11 option sets x SE 236 / PE 190).
3. **`bismark2bedGraph`** after `bismark_methylation_extractor`: per-position totals over all files, `--cutoff`, `--CX`, `%.15g` percent, `track type=bedGraph`, `.cov`, `--zero_based`; chromosome order = ordinal sort of the temp names built from the first file holding the chromosome. Oracle `bismark_postalign_bedgraph_oracle.tsv.gz` (13 runs + 4 hand-written files), `bismark_postalign_extractor_cpg_head.txt` (real extractor head).
4. **`coverage2cytosine`**: report, `--CX`, `--zero_based`, `--ff`, `--coverage_threshold`, `--nome-seq`, `--gc`, `--merge_CpG`, `--discordance`, `--drach`, context summary; Perl `substr` negative offsets and `sprintf("%.6f")` ties verified on the installed perl 5.38. Oracle `bismark_postalign_cytosine_oracle.tsv.gz` (14 pipeline + 15 edge settings; edge corpus `bismark_postalign_edge_genome.fa`, `bismark_postalign_edge.cov`, `bismark_postalign_edge_clean.cov` with chromosome starts and ends, N, lower case, uncovered / unknown chromosomes, a chromosome in two coverage blocks, a 1/511 tie).
5. Not ported: `--counts` of `bismark2bedGraph` is a no-op. (`--split_by_chromosome` and `--gzip` of `coverage2cytosine`: audit R4-A9 below.) No compiled binary was inspected.

### Audit R4-A3 (B15) — MCP reachability of the public methods

No new algorithm and no new source: the Bismark scripts of v0.24.2 and `samtools calmd` (htslib `bam_fillmd1_core`) are those of R3-A5 / R3-A3. The XM:Z strings (`BismarkMethylationCalls`), the extractor context files (`ToBismarkCallFiles`) and the MD tags (`AddMdTags`) had no MCP tool; `bismark_methylation_calls`, `bismark_methylation_extractor_files` and `add_md_tags` expose them, and the MCP tests lock them to the existing oracles (`bismark_postalign_xm_oracle.tsv`, `bismark_postalign_bedgraph_oracle.tsv.gz`, the `md` cases of `macs3_callvar_oracle.jsonl.gz`).

---

## Change History

- **2026-06-13**: Initial documentation.
- **2026-12-23**: Campaign review B15 — Bismark/methylpy oracles, bottom strand, contexts, non-conversion estimate, strand merging, seeded simulation.
- **2026-12-23**: Audit A17 (B15) — Bismark read alignment (single-end), gapped-read calling, MCP `align_bisulfite_reads` / `methylation_from_bisulfite_reads`.
- **2026-12-23**: Audit R2-A5 (B15) — paired-end Bismark alignment, local mode and further Bismark options (oracle data `bismark_pairs_*`, `bismark_local_*`, `bismark_options_oracle.tsv`).
- **2026-12-26**: Audit R3-A5 (B15) — Bismark `deduplicate_bismark`, `filter_non_conversion`, `bismark2bedGraph`, `coverage2cytosine` (incl. `--nome-seq`, `--gc`, `--merge_CpG`, `--drach`) and four MCP tools (oracle data `bismark_postalign_*`).
- **2026-12-30**: Audit R4-A12 (B15) — the Perl number formatter is one shared `PerlNumberFormat`; experiment over 100,038 doubles (exact ties included) against CPython `'%.Nf' % x` / `'%.15g' % x` (C-library printf): helper 0 differences, .NET 10 `ToString("F<N>")` 0 differences, so "ties to even" holds for .NET too and the earlier comment "breaks ties away from zero" was wrong. Reverse complement and logistic helpers deduplicated (no behaviour change).
- **2026-12-30**: Audit R6-A3 (B15) — `--yacht`, `NOMe_filtering`, `bismark2bedGraph --ucsc / --remove_spaces / --scaffolds`, `bismark --slam / --icpc` (oracle data `bismark_{yacht_nome,bedgraph_extras,slam}_oracle`).

### Audit R4-A9 (B15) — file layout: `coverage2cytosine --split_by_chromosome` / `--gzip`, `bismark2bedGraph` file names, Bismark `--gzip`

- Sources opened: `coverage2cytosine`, `bismark2bedGraph`, `bismark` and `bismark_methylation_extractor` of Bismark v0.24.2 (`raw.githubusercontent.com/FelixKrueger/Bismark/v0.24.2/`): `handle_filehandles` (file names, one handle per chromosome with `--split_by_chromosome`, the context summary opened by every call and written once, at the end, into the last handle; `.gz` through `| gzip -c -`, the summary is opened plain), the GpC and DRACH `$filehandles_func` closures (`.chr<name>` inserted before `.NOMe` / `.GpC_report.txt` / `_DRACH_report.txt`), `process_unprocessed_chromosomes` (one file per uncovered chromosome, also closed per chromosome), `combine_CpGs_to_single_CG_entity` (merged / discordant names from the `.gz`- and `.txt`-stripped report name; `--split_by_chromosome` with `--merge_CpG` is a `die`), `process_commandline`, and the `bismark2bedGraph` output naming (`.gz` appended, `bedGraph.gz` -> `bismark.cov.gz`, the zero-based coverage). `bismark --gzip` is documented as "Temporary bisulfite conversion files will be written out in a GZIP compressed form" (help text and lines 136-142: the temporary read files only), so it changes no output file and needs no port. `bismark_methylation_extractor --gzip` compresses the extractor context files and is passed on to `coverage2cytosine --gzip` (covered); the extractor's raw per-read text files are not produced by the library (it returns call records), so there is no file layout to port there.
- Oracle: the Perl scripts run unmodified on the edge-case corpus (`tools/review/oracles/B15/bismark_c2c_layout_oracle.py`; 24 `coverage2cytosine` runs and 5 `bismark2bedGraph` runs; options: `--split_by_chromosome` alone and with `--CX`, `--zero_based --ff`, `--coverage_threshold`, `--nome-seq`, `--gc`, `--drach`; `--gzip` alone and with `--CX --ff`, `--nome-seq`, `--gc`, `--merge_CpG --discordance`, `--drach`; both together; `-o x.CpG_report.txt` / `x.CX_report.txt`) -> `TestData/Epigenetics/bismark_c2c_layout_oracle.tsv.gz`, every file name and every line of every file (gzip files stored decompressed). Findings in the oracle that the port keeps: the whole-genome context summary lands in the file of the last chromosome opened (all other summary files are empty); a chromosome that returns in a later coverage block overwrites its earlier split file; a coverage chromosome absent from the genome gives empty files; the zero-based coverage of `bismark2bedGraph` is plain text named `<o>.bedGraph.gz.bismark.zero.cov`. No compiled binary was inspected.

### Audit R5-A1 / R5-A2 (B15) - main outputs of the Bismark scripts

- Sources opened (`raw.githubusercontent.com/FelixKrueger/Bismark/v0.24.2/`): `bismark` (SAM construction: `single_end_SAM_output`, `paired_end_SAM_output`, `make_mismatch_string`, `methylation_call`, the SE / PE report subroutines), `bismark_methylation_extractor` (`print_individual_C_methylation_states_*`, `handle_filehandles`, splitting report, M-bias output, the `--ignore` start adjustment that counts soft clips), `bam2nuc`, `bismark_genome_preparation` (`process_sequence`, conversion counts), `bismark2summary` (text table; HTML not reproduced).
- Oracle: the scripts run unmodified on the committed corpus genome and reads; the only changes to the environment are no-op `sleep` and dummy `plotly/` templates for `bismark2summary`. `make_mismatch_string` additionally fuzzed on 60,000 cases against the library MD (0 differences).
- Results: 16 SAM / report runs (4,903 SAM lines, 646 report lines) equal; 8 extractor runs x 7-8 option sets (231,091 file rows) equal; 8 `bam2nuc` runs (328 rows) equal; 6 genome conversions x 3 modes (2,258 rows) equal; `bismark2summary` 380 rows equal.
- BAM output (R6-A1, `bismark --bam`, F212-F214): source opened `bismark` v0.24.2 (`open (OUT,"| $samtools_path view -bSh 2>/dev/null - > $outfile")`, lines 1576-1581 and 1778-1781); oracle `samtools` 1.19.2 `view --no-PG -b` of the 15 real-bismark SAM texts above: decompressed BAM bytes equal, `samtools view -h` of that BAM gives the SAM text back unchanged on all 15 runs.
- Finding fixed on the way: the XM string of the earlier `BismarkMethylationCalls` wrote `.` where Bismark writes `U` / `u` (context beyond the read end); the calls now come from the single `methylation_call` port.
- Script quirk reproduced, extractor files only: with `--ignore` the script advances the start by the number of removed front operations including soft clips.

### Audit R6-A3 (B15) - yacht, NOMe_filtering, bedGraph options, SLAM-seq

- Sources opened (`raw.githubusercontent.com/FelixKrueger/Bismark/v0.24.2/`): `bismark_methylation_extractor` (`--yacht`: forced `--comprehensive --merge_non_CpG`, single-end only, start / end / orientation arithmetic after the CIGAR and `--ignore` / `--ignore_3prime` handling), `NOMe_filtering` (660 lines: `per_read_filtering`, `cytosine_lookup`), `bismark2bedGraph` (`--ucsc`, `--remove_spaces`, `--scaffolds` / `--gazillion` (`sort -k3,3V -k4,4n`), `--ample_memory`, `--buffer_size`), `bismark` (`biTransformFastQFiles_slam`, `methylation_call_slam`, `fix_IDs` with `--icpc`, the tab counter), `bismark_genome_preparation --slam`.
- Source check of A3.3: `--ample_memory` (sorting in Perl arrays instead of `sort`) and `--buffer_size` (the `sort -S` argument) change no output text (oracle runs `ample`, `ample_ucsc`, `buffer`, `buffer_pct`, `cx_ample`, `remove_ample` equal to the default runs); `--scaffolds` / `--gazillion` do change the text (chromosome order by GNU version sort of the field with its leading tab, so `.` / `..` sort last) and are ported.
- Oracle: the scripts run unmodified (`tools/review/oracles/B15/bismark_yacht_nome_oracle.py`: 72,093 rows, `--yacht` of 4 SE runs x 6 option sets and 19 `NOMe_filtering` runs; `bismark_bedgraph_extras_oracle.py`: 10,228 rows, 20 `bismark2bedGraph` runs + a 70-name `sort -k3,3V` list; `bismark_slam_oracle.py`: 105,749 rows, 14 `bismark` runs (SE / PE, directional / non-directional / PBAT / local / `--icpc`, `--slam` and normal genome) and 27 extractor runs on the SLAM SAM files) on the committed corpus genome and simulated reads whose names carry comments after a space or a tab.
- Results: all rows equal, 135 tests in three new classes. Findings fixed on the way: the report printed the "sequence IDs contain tab-stops" warning for FASTQ names with a tab; in `bismark` the counter is read after `fix_IDs` has already removed the tabs, so the line never appears (oracle runs `icpc_*_off`).
- Not reproduced, with proof: two chromosome names that are equal under version order but different (`chr01` / `chr1`) order their rows by the full line (read id) in the script; the aggregated calls do not carry the read id, so such input is rejected with an `ArgumentException`.
