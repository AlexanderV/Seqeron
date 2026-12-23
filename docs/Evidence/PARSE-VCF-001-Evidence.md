# Evidence: PARSE-VCF-001 - VCF Parsing

## Test Unit
**ID:** PARSE-VCF-001  
**Area:** FileIO  
**Algorithm:** VCF (Variant Call Format) Parsing

---

## Primary Sources

### 1. Wikipedia - Variant Call Format
**URL:** https://en.wikipedia.org/wiki/Variant_Call_Format  
**Accessed:** 2026-02-05 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)

#### Key Information Extracted:

**VCF Format Overview:**
- VCF is a standard text file format used in bioinformatics for storing gene sequence variations
- Developed in 2010 for the 1000 Genomes Project
- Current version: VCFv4.5 (October 2024)
- Tab-delimited format with 8 mandatory columns

**Column Specification (1-based positions):**
| Column | Name | Description |
|--------|------|-------------|
| 1 | CHROM | Chromosome/sequence name |
| 2 | POS | 1-based position on the sequence |
| 3 | ID | Variant identifier (e.g., rsID) or "." if unknown |
| 4 | REF | Reference base(s) at this position |
| 5 | ALT | List of alternative alleles (comma-separated) |
| 6 | QUAL | Quality score (Phred-scaled) or "." if missing |
| 7 | FILTER | PASS if passed all filters, or list of failed filters (semicolon-separated) |
| 8 | INFO | Key-value pairs (semicolon-separated) |
| 9 | FORMAT | Sample field format specification (optional) |
| 10+ | SAMPLE | Sample genotype data (optional) |

**Header Lines:**
- Lines starting with `##` are metadata lines
- `##fileformat=VCFvX.X` specifies the VCF version
- `##INFO=<...>` defines INFO field meanings
- `##FORMAT=<...>` defines FORMAT field meanings
- `##FILTER=<...>` defines FILTER meanings
- `#CHROM` line is the column header line

**Common INFO Fields:**
| Field | Description |
|-------|-------------|
| DP | Total depth across samples |
| AF | Allele frequency |
| NS | Number of samples with data |
| DB | dbSNP membership (flag) |
| AA | Ancestral allele |

**Common FORMAT Fields:**
| Field | Description |
|-------|-------------|
| GT | Genotype |
| DP | Read depth |
| AD | Allele depth |
| GQ | Genotype quality |
| PL | Phred-scaled genotype likelihoods |

**Variant Classification Rules:**
- SNP: ref and alt are both single nucleotides with different values
- MNP: ref and alt are equal length (>1) with different values
- Insertion: alt longer than ref (commonly ref is 1 base)
- Deletion: ref longer than alt (commonly alt is 1 base)
- Symbolic: alt starts with `<` (e.g., `<DEL>`, `<INS>`, `<DUP>`)

**Genotype Notation:**
- `0/0`: Homozygous reference
- `0/1` or `1/0`: Heterozygous
- `1/1`: Homozygous alternate
- `|` indicates phased genotypes
- `/` indicates unphased genotypes
- `.` indicates missing data

---

### 2. Danecek et al. (2011) - The Variant Call Format and VCFtools
**Reference:** Danecek P, et al. "The variant call format and VCFtools." Bioinformatics. 2011;27(15):2156-2158.  
**DOI:** 10.1093/bioinformatics/btr330  
**PMID:** 21653522

#### Key Information:
- Authoritative paper defining the VCF format
- Establishes parsing and validation conventions
- Defines expected behavior for missing values (`.`)

---

### 3. SAMtools HTS-Specs VCF Specification
**URL:** https://samtools.github.io/hts-specs/VCFv4.3.pdf  
**Version:** VCF 4.3

#### Key Information:
- Official specification maintained by GA4GH
- Defines strict parsing rules
- Specifies error handling for malformed records

---

### 4. EMBL-EBI VCF Training
**URL:** https://www.ebi.ac.uk/training/online/courses/human-genetic-variation-introduction/variant-identification-and-analysis/understanding-vcf-format/  
**Accessed:** 2026-02-05

#### Key Information:
- VCF is scalable and flexible
- Standard input for variant analysis tools like VEP
- Standard output from variant callers like GATK

---

## Edge Cases (Source-Derived)

### From VCF Specification (Wikipedia/Danecek 2011):

1. **Missing Values:**
   - Quality score "." → null/missing
   - ID "." → no identifier
   - Filter "." → no filtering has been applied to the record (per GATK: "If the FILTER value is '.', then no filtering has been applied"). This is **not** equivalent to PASS. PASS means the record was evaluated and passed all filters.
   - INFO "." → no info fields

2. **Multi-allelic Variants:**
   - ALT field can contain multiple alleles: `A,C,G`
   - Each represents a different alternate allele at the same position

3. **Complex Filters:**
   - Multiple failed filters: `LowQual;LowCov`
   - Single passing: `PASS`

4. **Genotype Edge Cases:**
   - Phased vs unphased: `0|1` vs `0/1`
   - Missing allele: `./0`, `0/.`, `./.`
   - Multi-allelic reference: `1/2` (both alleles are alternates)
   - Missing allele "." in genotype → zygosity is indeterminate (neither het nor hom). Per Danecek 2011: "." represents missing data.

5. **Symbolic Alleles:**
   - Structural variants: `<DEL>`, `<INS>`, `<DUP>`, `<INV>`, `<CNV>`
   - Breakend notation (VCF 4.3 §5.4, all 4 forms): `]p]t`, `[p[t`, `t[p[`, `t]p]`
   - Spanning deletion placeholder: `*` (VCF 4.3 §5.5) — classified as Symbolic

6. **Malformed Records:**
   - Invalid position (non-integer) → skip record
   - Fewer than 8 columns → skip record

---

## Test Datasets

### Dataset 1: Basic VCF with Samples (Wikipedia Example)
```
##fileformat=VCFv4.3
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample1
chr1	100	rs123	A	G	99	PASS	DP=50	GT	0/1
chr1	200	.	C	T	50	.	DP=30	GT	0/0
chr2	300	rs456	G	A,C	80	PASS	DP=40	GT	1/2
```

### Dataset 2: Variant Types (Derived from Specification)
```
##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	99	PASS	.        # SNP
chr1	200	.	AT	GC	99	PASS	.       # MNP
chr1	300	.	A	ATG	99	PASS	.      # Insertion
chr1	400	.	ATG	A	99	PASS	.      # Deletion
chr1	500	.	A	<DEL>	99	PASS	.    # Symbolic
```

### Dataset 3: Ti/Tv Transitions and Transversions
```
Transitions (purines A↔G, pyrimidines C↔T):
- A→G, G→A, C→T, T→C

Transversions (purine↔pyrimidine):
- A→C, A→T, G→C, G→T, C→A, C→G, T→A, T→G
```

---

## Testing Methodology

### Required Test Categories:

1. **Parsing Tests:**
   - Empty/null content → empty result
   - Valid VCF → correct records
   - Header extraction → correct metadata
   - Sample parsing → correct genotypes

2. **Variant Classification Tests:**
   - SNP detection (single-base substitution)
   - MNP detection (multi-nucleotide polymorphism)
   - Insertion detection (alt > ref)
   - Deletion detection (ref > alt)
   - Symbolic allele detection

---

## Coverage Classification Audit

**Date:** 2026-03-11 | **Total: 74 tests** (47M + 7S + 2C + 18 extra)

### Actions

| Action | Count | Details |
|--------|-------|---------|
| ⚠ Strengthened | 11 | M03, M04, M05, M06, M07, M08, M18, M22, M40, M42, S04 — exact assertions instead of permissive Contains/GreaterThan |
| ❌ Added | 2 | C01 (Parse_LargeFile_PerformsEfficiently), C02 (CalculateAlleleFrequency_ReturnsFrequency) |
| 🔁 Removed | 1 | GetAlleleDepth_ValidIndex_ReturnsDepths (duplicate of S05) |

### Theory Compliance Verification

| # | Aspect | Status |
|---|--------|--------|
| 1 | FILTER "." ≠ PASS (VCF Spec, GATK) | ✅ Code and tests correct |
| 2 | Missing allele "." → zygosity unknown (Danecek 2011) | ✅ IsHet returns false |
| 3 | Ti/Tv iterates all ALT alleles (Danecek 2011) | ✅ Multi-allelic loop correct |
| 4 | "*" = Symbolic (VCF 4.3 §5.4) | ✅ Classified correctly |
| 5 | Breakend 4 forms (VCF 4.3 §5.4) | ✅ Detected via [ ] chars |
| 6 | Variant classification (Wikipedia) | ✅ SNP/MNP/Ins/Del/Complex/Symbolic |
| 7 | Malformed line skip (VCF Spec) | ✅ <8 cols or bad POS → null |
| 8 | Quality "." → null (VCF Spec) | ✅ Parsed correctly |
| 9 | INFO flags as key="true" (VCF Spec) | ✅ No-value entries stored |
| 10 | Allele frequency formula (standard AF) | ✅ alt_count/total_alleles |

**Result:** No deviations. No tests tailored to implementation quirks.

3. **Filter Tests:**
   - Filter by chromosome
   - Filter by region (position range)
   - Filter by quality threshold
   - Filter PASS only
   - Filter by variant type

4. **Genotype Analysis Tests:**
   - Homozygous reference detection (0/0)
   - Homozygous alternate detection (1/1, 2/2)
   - Heterozygous detection (0/1, 1/2)
   - Phased vs unphased handling

5. **Statistics Tests:**
   - Variant counts by type
   - Chromosome distribution
   - Ti/Tv ratio calculation
   - Passing variant counts

6. **Edge Case Tests:**
   - Missing quality values
   - Missing IDs
   - Multi-allelic sites
   - Multiple filter values
   - Malformed lines (skip gracefully)

7. **I/O Tests:**
   - File parsing
   - Round-trip (write and re-read)

---

## Invariants (Source-Derived)

1. **Position Invariant:** POS is always 1-based positive integer
2. **Quality Invariant:** QUAL is non-negative when present, or null when "."
3. **Filter Invariant:** FILTER "PASS" = record evaluated and passed all filters. FILTER "." = no filtering applied (record unevaluated). These are distinct states per VCF 4.3 spec and GATK documentation.
4. **Variant Length Invariant:** |len(ALT) - len(REF)| gives indel length for sequence alleles; symbolic alleles take it from SVLEN/END (§7)
5. **Ti/Tv Ratio Invariant:** Typically 2.0-2.1 for whole genome, ~3.0 for exome in humans. Ti/Tv ratio must account for all ALT alleles at multi-allelic sites, not just the first.
6. **Missing Genotype Invariant:** Allele value "." in GT field = missing data (Danecek 2011). Zygosity (het/hom) is indeterminate when any allele is missing.
7. **Spanning Deletion Invariant:** ALT value "*" = upstream deletion spanning this position (VCF 4.3 §5.5). Classified as Symbolic, not SNP/indel.

---

## Test Coverage

### Reference Data Tests (Added 2026-02-05)
Tests validated against real-world VCF sources:

**1000 Genomes Project:**
- `Parse_1000GenomesFormat_CommonSnps_ParsedCorrectly` - validates common SNP format with real rsIDs
- `Parse_1000GenomesFormat_MultiAllelicSite` - validates multi-allelic variant parsing
- `Parse_1000GenomesFormat_InfoFields` - validates AF, DP, NS info field parsing

**ClinVar Database:**
- `Parse_ClinVarFormat_PathogenicVariants_ParsedCorrectly` - validates pathogenic variant format
- `Parse_ClinVarFormat_InfoFieldExtraction` - validates CLNSIG, CLNDN fields
- `Parse_ClinVarFormat_StructuralVariants` - validates symbolic allele parsing (<DEL>, <INS>)

---

## References Summary

| Source | Type | Key Contribution |
|--------|------|------------------|
| Wikipedia VCF | Encyclopedia | Format overview, column specs, common fields |
| Danecek et al. (2011) | Peer-reviewed | Authoritative format definition |
| SAMtools HTS-specs | Specification | Official format specification |
| EMBL-EBI Training | Educational | Usage context, tool integration |
| 1000 Genomes Project | Reference Data | Real-world SNP validation |
| ClinVar Database | Reference Data | Pathogenic variant validation |

---

## Notes

- VCF is the de facto standard for variant data exchange
- Implementation follows VCFv4.3 specification
- Parser gracefully handles malformed data by skipping invalid lines

---

## Change History
- **2026-03-11**: Spec-compliance audit — corrected 5 deviations: FILTER "." ≠ PASS distinction, missing allele zygosity, multi-allelic Ti/Tv, "*" spanning deletion, all 4 breakend forms. Updated Edge Cases, Invariants, and References sections.
- **2026-02-05**: Added reference data tests from 1000 Genomes Project and ClinVar.
- **2026-02-05**: Initial documentation.

---

## 7. Review 2026-09 (B20): specification and reference oracles (2026-12-23)

Sources opened: VCF v4.3, v4.4, v4.5 LaTeX (`raw.githubusercontent.com/samtools/hts-specs/master/`); htslib
`vcf.c` `bcf_set_variant_type`, `vcfutils.c` `bcf_gt_type`; bcftools `vcfstats.c`. Run: bcftools 1.19
(htslib 1.19), pysam 0.24.1. The Wikipedia-derived classification rules above ("alt longer than ref" =
insertion, etc.) are superseded by the htslib rules below.

Spec §1.1 example (5 records):

| Query | Result |
|-------|--------|
| `bcftools query -f '%TYPE'` | SNP, SNP, SNP, REF (`T .`), INDEL (`GTC G,GTCT`) |
| `bcftools stats` | SNPs 3, MNPs 0, indels 1, others 0, no-ALTs 1; TSTV ts 2, tv 2, ts/tv 1.00 |
| `+fill-tags` AC/AN | 3/6, 1/6, 2,4/6, ./6, 3,1/6 |

Allele types (`%TYPE`): `GTC>GTCT` INDEL(ins); `GTC>G` INDEL(del); `AT>GT`, `TA>TG` SNP; `AC>GT` MNP; `A>TG`,
`ACG>TG`, `A><DEL>`, breakend OTHER; `A><NON_REF>,<*>` REF; `N,*,C` SNP,OVERLAP. `view -v snps` and
`-v indels` both select `A>AT,G`. `A>a`: htslib reports SNP for single bases differing only in case; here it is
`Reference` because the spec makes allele case insignificant.

Genotypes (`bcftools view -g`): hom = `0, 1, 0/0, 1/1, 2/2, 0/0/0, 1/1/1, 1|1`; het = `0/1, 1/2, 0/0/1, 0|1`;
miss = `., ./0, ./1, ./.`.

Ti/Tv: N is excluded (`do_snp_stats`: `bcf_acgt2int < 0`). `AT>GT` counts as a transition; `TA>TG` is skipped by
bcftools 1.19 (it reads the first base of each allele) but counted here as A>G.

Writer (pysam): QUAL 29 is written `29`; a record without FORMAT data in a file with samples is written with
`.` in FORMAT and every sample column. `inf`, `-Infinity`, `nan` QUAL values are accepted; POS -5 is rejected.

## Audit R1-WP4 (B20, 2026-12-23): record overlap, percent encoding, validation

Sources: VCF 4.3 LaTeX (hts-specs; §1.2 percent encoding, §1.3 types, §1.6 columns, §5.4 breakends incl.
telomere records `.[13:123457[`); htslib 1.24 `vcf.c` `get_rlen`, `hts_internal.h` `svlen_on_ref_for_vcf_alt`,
`synced_bcf_reader.c` `_set_variant_boundaries`, `tbx.c` `tbx_parse1`. References run: pysam 0.24.1 (htslib /
bcftools 1.24), EBI vcf-validator 0.10.2, vcftools 0.1.16 `vcf-validator`, vcfpy 0.14.2.

- `bcftools view -r --regions-overlap 0|1|2` on indexed BCF, random records (indels, MNP, `.`, `*`, symbolic with
  SVLEN/END, gVCF LEN): 8 seeds x 600 queries, 0 differences; `GetRecordEnd` = pysam `stop` on all records.
- Same queries on tabix-indexed VCF.gz differ only for the last base of SVLEN-only symbolic alleles (`tbx.c`
  lacks the `+1` of `get_rlen`).
- `RejectedByHtslib` vs pysam reading: 4 x 700 one-record files, 0 differences.
- Flagged/not flagged vs EBI (same files): the remaining differences are rules EBI adds beyond this scope
  (padding-base warning, AF in [0,1], repeated ALT, `<*>` genotype warning), EBI counting `%3A` as three
  characters, EBI rejecting the spec's telomere breakend form, and checks EBI skips (Flag with value, Float /
  empty values in FORMAT, `0/`). The spec's example file has no diagnostics.
- Percent decoding: pysam keeps the text; vcfpy decodes the same table but turns `%253A` into `:` (sequential
  replacement); a single pass gives `%3A`.

## Audit R1-WP7 (B20, 2026-12-23): BGZF, BCF2, tabix / CSI

Sources opened: hts-specs `VCFv4.3.tex` §6 (BCF2), `SAMv1.tex` (BGZF, virtual offsets, EOF marker), `tabix.tex`,
`CSIv1.tex`; htslib 1.24 `vcf.c` (`bcf_hdr_parse`, `bcf_hdr_register_hrec`, `bcf_read1_core`,
`bcf_record_check`, `vcf_format`, `bcf_fmt_array`, `bcf_format_gt_v2`, `get_rlen`), `kstring.c` (`kputd`),
`tbx.c` (`tbx_parse1`, `tbx_readrec`), `hts.c` (`hts_itr_query`), `hts_internal.h`.

Differential runs on random files (random typed INFO/FORMAT of every Number, extreme integers and floats, 0-30
samples, ploidy 1-4, VCF 4.2/4.3/4.4, gVCF, symbolic alleles, contigs up to 2^31-2):

- BCF text (header and records) vs pysam: 460 BCF files (about 117,000 records), 0 differences; further 180 files
  (BGZF, uncompressed, `annotate -x` with IDX gaps; 46 sources written by bcftools 1.19), 0 differences.
- `IndexedVcfReader` vs `bcftools view -r` 1.24: with at most 6 ALT alleles, 220 files x 2 formats x 60 regions,
  0 differences on BCF; VCF.gz differs only where the region starts at the last base of a `SVLEN` allele (22 cases).
  With up to 17 ALTs, 200 files: BCF 0 differences; all VCF.gz differences are that case (23) or htslib's
  allele-bitmap error for ALT >= 8 (496 extra records of this reader).
- `TabixReader` vs pysam `TabixFile.fetch` (BED, GFF, VCF, SAM, generic, skip lines, tbi and csi with
  min_shift 12/14/16): 310 files, 24,800 queries, 0 differences; indexes built by `tabix` 1.19: 100 files,
  8,000 queries, 0 differences.
- 4,000 mutated or truncated BCF / CSI / TBI inputs: each run either succeeded or threw `InvalidDataException`.

## Audit R2-WP3 addendum: header validation (A2-14)

- VCF 4.3 LaTeX §1.4 (meta-information: "All structured lines require an ID which must be unique within their type"; optional fields quoted; Flag Number 0; contig md5 "32 character lowercase hexadecimal"), §1.5 (header line), reserved key tables.
- EBI vcf-validator 0.10.2 (run): 70 single-violation probes and its own `test/input_files/v4.3` meta/header corpus; vcftools `vcf-validator` and pysam (run) for `RejectedByHtslib`. Of 122 invalid header files in the corpus 13 are not flagged: empty file, ALT SV prefix, assembly/pedigreeDB URL syntax, contig `1.*` (allowed by the specification regex), META/PEDIGREE/SAMPLE value rules.
- Reserved keys: INFO `SB`, `MQ` and FORMAT `PP` are not enforced (vcf-validator accepts other definitions).

## Audit R2-WP4 (A2-15): BGZF, tabix/CSI and BCF writing

Sources: SAMv1 §4.1, `tabix.tex`, `CSIv1.tex`, htslib 1.24 `bgzf.c`, `hts.c`, `tbx.c`, `vcf.c`. Oracle: `tools/review/oracles/B20/writers_crosscheck.py bgzf tabix bcf` (pysam 0.24.1 / htslib 1.24, `bgzip`, `bcftools`): 7 BGZF files (block sizes, EOF marker, decompressed by bgzip, pysam, gzip); 80 TBI/CSI indexes (BED, GFF, SAM, VCF, generic; min_shift 9, 14, 17) with equal content and region queries; 20 BCF files (VCF 4.2-4.5, 0-130 samples, 25,920 records) byte-identical to `bcftools view -Ob` after decompression, CSI equal to `bcftools index`. 0 differences.

## Audit R3-WP1: file and record rules of validation; SAM CIGAR

Sources: VCF 4.3 LaTeX §1.2 ("VCF files must not contain a byte order mark"; disallowed control characters;
"Line separators must be CR+LF or LF"), §1.6 ("The last data line must end with a line separator"), §1.6.1
("All entries for a specific CHROM must form a contiguous block"; "Positions are sorted numerically, in
increasing order, within each reference sequence CHROM"; multiple records may share a POS), §1.6.2 (GP "in the
range 0 to 1"), §3 (CNP "0 to 1-scaled"); VCF 4.1 / 4.2 (GP phred-scaled). EBI vcf-validator 0.10.2 source
`record.cpp` (ALT equal to REF; AF in [0,1]; CIGAR `([0-9]+[MIDNSHPX])+`; GP/CNP range), `record_cache.hpp` and
`normalizer.cpp` (duplicate variants; symbolic ones are warnings), `store_parse_policy.cpp` (`check_sorted`).
Run: the validator binary on one-rule probes and on its own `test/input_files` (v4.1-v4.4, 1,000 files).

- Corpus, before -> after: `failed/` flagged 651 -> 668 of 865; `passed/` 87 -> 89 of 135. The two new ones are
  `assembly_checker/passed/passed_empty_vcf` (empty files; vcf-validator itself rejects them). No other passed
  file gained a diagnostic (the other flags are the specification rules of R1-WP4 / R2-WP3).
- Deliberate differences from vcf-validator: REF/ALT compared without regard to case (spec); GP range only from
  VCFv4.3 (4.1/4.2 define GP as phred-scaled); CIGAR `=` accepted when percent-encoded (SAM grammar; the
  validator's regex omits `=`); `.` in CIGAR / GP is missing, not an error.
- ID repeated across records stays unreported: vcf-validator accepts it and its corpus has such a passing file.
- SAM CIGAR (`Seqeron.Genomics.Core.Cigar`): SAMv1 §1.4 regex `\*|([0-9]+[MIDNSHP=X])+`, §1.4.6 operation and
  clipping rules, §4.2 `op_len<<4|op` in 32 bits. pysam 0.24.1 (htslib) on the same strings: equal operations
  and reference lengths; rejects `268435456M` ("CIGAR length too long"), accepts `268435455M`, `0M`; also
  accepts `B` (not in the specification, rejected here). 20,000 random CIGARs: query length equal; reference length equal except where no operation consumes the reference (htslib `bam_endpos` reports 1, `Cigar.ReferenceLength` 0; 3,086 cases).


## Audit R3-WP3 (version-dependent rules)

Opened: EBI vcf-validator 0.10.2 `inc/vcf/file_structure.hpp` (predefined tags per version, SV types, SVCLAIM
values), `record.cpp` (SVLEN, SVCLAIM, tandem repeats, intervals, PSL/PSO/PSQ, CICN), `meta_entry.cpp`,
`vcf.ragel` / `vcf_v41..v44.ragel` (url, identifier, META / SAMPLE / PEDIGREE grammar); VCF 4.4 §1.4 (ALT types),
§3 (SV INFO keys), §1.6.2 (PSL, PSO); VCF 4.5 (the same sentences, FORMAT Number LA/LR/LG/M).

- Corpus (`test/input_files`, 1,000 files), before -> after: `failed/` flagged 668 -> 849 of 865; `passed/` 89 -> 87
  of 135; no passing file gained a diagnostic, and the false ones for 4.1/4.2 PEDIGREE without ID and FORMAT
  Number=P are gone.
- 45 one-rule 4.4 records compared with `vcf_validator`: the same verdict in 40; the other 5 are "must" sentences
  of the specification it does not check (RUS alphabet, CIRB / CIPOS / CIEND bounds, PS with PSL).
- The specification's verbatim examples gain no diagnostic apart from placeholder templates (`url`, `URL`).

## Truncated input and reserved values (B20 R3-WP5, F131-F136)

Opened: htslib behaviour run (bcftools / bgzip / tabix 1.19, pysam 0.24.1, gzip 1.12) on files cut inside the first
block, on and after a block boundary, before and inside the end-of-file marker; VCF 4.1-4.5 (INFO text, SV INFO
keys, END, local alleles, reserved tables); vcf-validator 0.10.2 `record.cpp` and binary run on the same records.
`bcftools view` and pysam fail on every cut, also on a block boundary ("no BGZF EOF marker"); `bgzip -t`, `gzip -t`
and `tabix` accept the boundary cut. Corpus of 1002 files: diagnostics unchanged.

## VCF 4.5 base modifications (F137)

Source: samtools/hts-specs `VCFv4.5.tex`, "Individual format field format", the GT key and the reserved keys
(read 2026-12-23). The four example records are the oracle (values per record: 1, 3, 2 + 2, 5); htslib and
vcf-validator 0.10.2 do not check these counts.

## Pipes and streaming file readers (F138, F139)

No format rule changes, so the oracle is the previous implementation: `ValidateFile` diagnostics (all fields),
`ParseFile` and `ParseFileWithHeader` results and exceptions are identical before and after on 3411 VCF / BCF files
(the vcf-validator 0.10.2 test files, earlier review fixtures and generated line-separator, byte-order-mark,
encoding and truncation cases) and on 1500 generated files of duplicate and unsorted variants. Fed through a FIFO
the results are the same except the messages for truncated BGZF input. A 290 MB VCF of 7,000,000 records (and its
BGZF, gzip and BCF forms) validates and parses with a peak resident set of 58-70 MB under a 256 MB heap limit;
the previous code ran out of memory under that limit.
