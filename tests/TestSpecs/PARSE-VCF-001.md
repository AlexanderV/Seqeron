# TestSpec: PARSE-VCF-001

## Test Unit Information

| Field | Value |
|-------|-------|
| **ID** | PARSE-VCF-001 |
| **Area** | FileIO |
| **Title** | VCF Parsing |
| **Canonical Class** | `VcfParser` |
| **Complexity** | O(n) |
| **Status** | ☑ Complete |

---

## Methods Under Test

| Method | Type | Description |
|--------|------|-------------|
| `Parse(content)` | Canonical | Parse VCF content to records |
| `ParseFile(filePath)` | File I/O | Parse VCF from file |
| `ParseWithHeader(content)` | Extended | Parse with header extraction |
| `ClassifyVariant(record)` | Classification | Determine variant type |

### Supporting Methods

| Method | Category |
|--------|----------|
| `IsSNP(record)` | Type check |
| `IsIndel(record)` | Type check |
| `GetVariantLength(record)` | Measurement |
| `FilterByChrom(records, chrom)` | Filtering |
| `FilterByRegion(records, chrom, start, end)` | Filtering |
| `FilterByQuality(records, minQuality)` | Filtering |
| `FilterPassing(records)` | Filtering |
| `FilterSNPs(records)` | Filtering |
| `FilterIndels(records)` | Filtering |
| `FilterByInfo(records, key, predicate)` | Filtering |
| `GetGenotype(record, sampleIndex)` | Genotype |
| `IsHomRef(record, sampleIndex)` | Genotype |
| `IsHomAlt(record, sampleIndex)` | Genotype |
| `IsHet(record, sampleIndex)` | Genotype |
| `GetReadDepth(record, sampleIndex)` | Sample data |
| `GetAlleleDepth(record, sampleIndex)` | Sample data |
| `CalculateStatistics(records)` | Statistics |
| `CalculateTiTvRatio(records)` | Statistics |
| `WriteToStream(writer, records)` | Writing |
| `GetInfoValue(record, key)` | INFO access |
| `GetInfoInt(record, key)` | INFO access |
| `GetInfoDouble(record, key)` | INFO access |
| `HasInfoFlag(record, key)` | INFO access |

---

## Test Categories

### Must Tests (Evidence-Based)

| ID | Test | Source | Rationale |
|----|------|--------|-----------|
| M01 | Parse_EmptyContent_ReturnsEmpty | VCF Spec | Empty input handling |
| M02 | Parse_NullContent_ReturnsEmpty | VCF Spec | Null safety |
| M03 | Parse_ValidVcf_ReturnsRecords | Wikipedia | Basic parsing |
| M04 | Parse_SkipsMetadataLines | VCF Spec | ## lines are metadata |
| M05 | Parse_MultipleAlternates_ParsedCorrectly | VCF Spec | Multi-allelic sites |
| M06 | ParseWithHeader_ReturnsHeaderAndRecords | VCF Spec | Header extraction |
| M07 | ParseWithHeader_SampleNames_Parsed | VCF Spec | Sample column parsing |
| M08 | ParseWithHeader_InfoFields_Parsed | VCF Spec | INFO metadata parsing |
| M09 | ClassifyVariant_SNP_ReturnsSnp | Wikipedia | Single-base substitution |
| M10 | ClassifyVariant_Insertion_ReturnsInsertion | Wikipedia | Alt > Ref |
| M11 | ClassifyVariant_Deletion_ReturnsDeletion | Wikipedia | Ref > Alt |
| M12 | IsSNP_ForSnp_ReturnsTrue | Wikipedia | SNP detection |
| M13 | IsIndel_ForInsertion_ReturnsTrue | Wikipedia | Indel detection |
| M14 | GetVariantLength_Insertion_ReturnsCorrectLength | VCF Spec | Length calculation |
| M15 | GetVariantLength_Deletion_ReturnsCorrectLength | VCF Spec | Length calculation |
| M16 | FilterByChrom_ReturnsMatchingChromosome | VCF Spec | Chromosome filtering |
| M17 | FilterByRegion_ReturnsVariantsInRegion | VCF Spec | Position filtering |
| M18 | FilterByQuality_FiltersLowQuality | VCF Spec | Quality filtering |
| M19 | FilterPassing_ReturnsOnlyPassing | VCF Spec | PASS filter |
| M20 | FilterSNPs_ReturnsOnlySNPs | Wikipedia | Type filtering |
| M21 | FilterIndels_ReturnsOnlyIndels | Wikipedia | Type filtering |
| M22 | FilterByInfo_FiltersCorrectly | VCF Spec | INFO filtering |
| M23 | GetGenotype_ReturnsGenotype | VCF Spec | GT extraction |
| M24 | IsHomRef_ForHomRef_ReturnsTrue | Wikipedia | 0/0 detection |
| M25 | IsHomAlt_ForHomAlt_ReturnsTrue | Wikipedia | 1/1 detection |
| M26 | IsHet_ForHet_ReturnsTrue | Wikipedia | 0/1 detection |
| M27 | GetReadDepth_ReturnsDepth | VCF Spec | DP extraction |
| M28 | CalculateStatistics_ReturnsCorrectCounts | VCF Spec | Statistics |
| M29 | CalculateStatistics_PassingCount_Correct | VCF Spec | Pass count |
| M30 | CalculateStatistics_ChromosomeCounts_Correct | VCF Spec | Chrom distribution |
| M31 | CalculateTiTvRatio_ReturnsRatio | Danecek 2011 | Ti/Tv calculation |
| M32 | GetInfoValue_ReturnsValue | VCF Spec | INFO access |
| M33 | GetInfoValue_NonexistentKey_ReturnsNull | VCF Spec | Missing key handling |
| M34 | GetInfoInt_ReturnsInteger | VCF Spec | Integer parsing |
| M35 | GetInfoDouble_ReturnsDouble | VCF Spec | Float parsing |
| M36 | HasInfoFlag_ForExistingFlag_ReturnsTrue | VCF Spec | Flag detection |
| M37 | Parse_MissingQuality_QualIsNull | VCF Spec | "." quality handling |
| M38 | Parse_MissingId_IdIsDot | VCF Spec | "." ID handling |
| M39 | Parse_EmptyFilter_FilterIsEmpty | VCF Spec | "." filter handling |
| M40 | Parse_MultipleFilters_AllParsed | VCF Spec | Semicolon-separated |
| M41 | Parse_MalformedLine_Skips | VCF Spec | Error resilience |
| M42 | WriteAndRead_Roundtrip_PreservesData | Implementation | Data integrity |
| M43 | IsHet_MissingAllele_ReturnsFalse | Wikipedia, Danecek 2011 | "." = missing allele, cannot determine zygosity |
| M44 | FilterPassing_ExcludesUnfilteredDotRecords | VCF Spec, GATK | "." = unfiltered ≠ PASS |
| M45 | ClassifyVariant_SpanningDeletionStar_ReturnsSymbolic | VCF 4.3 Spec §5.4 | "*" = spanning deletion placeholder |
| M46 | CalculateStatistics_PassingCount_ExcludesUnfiltered | VCF Spec | PassingCount only counts PASS, not "." |
| M47 | CalculateTiTvRatio_MultiAllelic_CountsAllSnpAlts | Danecek 2011 | All ALT alleles at multi-allelic sites |

### Should Tests (Extended Validation)

| ID | Test | Rationale |
|----|------|-----------|
| S01 | ParseFile_NonexistentFile_Throws | FileNotFoundException (B20 F75) |
| S02 | ParseFile_ValidFile_ParsesRecords | File I/O integration |
| S03 | ParseFileWithHeader_ValidFile_ReturnsHeaderAndRecords | File I/O with header |
| S04 | NonSeekableInput_Tests | Path readers on a FIFO (plain, gzip, BGZF, truncated); VCF file readers stream; `ValidateFile` equals `Validate` on out-of-order duplicates (B20 F138, F139) |
| S04 | WriteToStream_ProducesValidVcf | Output formatting |
| S05 | GetAlleleDepth_ReturnsDepths | AD field handling |
| S06 | ClassifyVariant_MNP_ReturnsMnp | MNP classification |
| S07 | ClassifyVariant_Symbolic_ReturnsSymbolic | <DEL> etc. handling |

### Could Tests (Nice-to-Have)

| ID | Test | Rationale |
|----|------|-----------|
| C01 | Parse_LargeFile_PerformsEfficiently | Performance baseline |
| C02 | CalculateAlleleFrequency_ReturnsFrequency | Population analysis |

---

## Test Data

### SimpleVcf
```vcf
##fileformat=VCFv4.3
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample1	Sample2
chr1	100	rs123	A	G	99	PASS	DP=50	GT:DP	0/1:25	1/1:30
chr1	200	.	C	T	50	.	DP=30	GT:DP	0/0:15	0/1:20
chr2	300	rs456	G	A,C	80	PASS	DP=40	GT:DP	1/2:20	0/1:25
```

### VcfWithIndels
```vcf
##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	AT	99	PASS	.
chr1	200	.	ATG	A	99	PASS	.
chr1	300	.	A	G	99	PASS	.
```

### VcfWithFilters
```vcf
##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	99	PASS	.
chr1	200	.	C	T	20	LowQual	.
chr1	300	.	G	A	10	LowQual;LowCov	.
```

---

## Invariants

1. **Position is 1-based positive integer** (VCF Spec §1.4.1)
2. **Quality is null or non-negative** (Phred-scaled: −10 log₁₀ p)
3. **FILTER "PASS" = passed all filters; "." = no filtering applied** (VCF Spec, GATK)
4. **Variant length = |len(ALT) − len(REF)|** (standard representation)
5. **Ti/Tv ratio is null when no transversions exist** (division by zero)
6. **"." in genotype = missing allele; missing alleles cannot determine zygosity** (Wikipedia, Danecek 2011)
7. **"*" in ALT = spanning deletion; classified as Symbolic** (VCF 4.3 Spec §5.4)

---

## Deviations and Assumptions

Allele typing, genotype classes, statistics and Ti/Tv follow htslib/bcftools (see Evidence §7); the two
intentional differences from bcftools 1.19 (`A>a` is Reference; padded `TA>TG` is counted in Ti/Tv) are listed
there. The S/M rows above that cite Wikipedia for variant types are superseded by §"Conformance" below.

All behaviors are evidence-backed:

| # | Behavior | Justification | Source |
|---|----------|---------------|--------|
| 1 | FILTER "." = unfiltered, distinct from PASS | VCF spec: "." means no filtering applied; PASS means passed all filters | GATK: "If the FILTER value is '.', then no filtering has been applied" |
| 2 | Missing genotype alleles ("." in GT) → zygosity unknown | VCF spec: "." = missing allele data | Wikipedia: ". indicates missing data"; Danecek 2011: "Missing values are represented with a dot" |
| 3 | Ti/Tv ratio iterates all ALT alleles at multi-allelic sites | Each ALT allele is an independent observation | Danecek 2011: ALT = "comma separated list of alternate non-reference alleles" |
| 4 | "*" in ALT classified as Symbolic | VCF 4.3 spec: "*" = allele missing due to upstream deletion | VCF 4.3 §5.4 spanning deletion notation |
| 5 | Breakend notation detected by presence of `[` or `]` in ALT | VCF spec defines 4 breakend forms: `]p]t`, `[p[t`, `t[p[`, `t]p]` | Danecek 2011 Fig 1; VCF 4.3 §5.4 |
| 6 | Malformed lines (non-integer POS, <8 columns) silently skipped | Graceful error handling per parser convention | VCF spec: 8 mandatory columns; POS is 1-based integer |
| 7 | INFO flags stored as key="true" in dictionary | VCF spec: Number=0 flags appear without value | Wikipedia: "DB" (dbSNP membership) is a flag |

---

## Coverage Classification Audit

**Total tests: 74** (47 Must + 7 Should + 2 Could + 18 extra)

### Actions Taken

| Action | Tests | Details |
|--------|-------|---------|
| ⚠ Strengthened | M03, M04, M05, M06, M07, M08, M18, M22, M40, M42, S04 | Exact values instead of permissive Contains/GreaterThan; count assertions added; all records verified |
| ❌ Added | C01, C02 | Parse_LargeFile_PerformsEfficiently, CalculateAlleleFrequency_ReturnsFrequency |
| 🔁 Removed | GetAlleleDepth_ValidIndex_ReturnsDepths | Duplicate of S05 (same AD=15,10 → [15,10] assertions) |

### Strengthening Details

| Test | Before | After |
|------|--------|-------|
| M03 | Only first record, 4 fields | All 3 records, all core fields (Chrom, Pos, Id, Ref, Alt[], Qual, Filter[]) |
| M04 | Only count=3 | Count + metadata content exclusion check |
| M05 | `Contains.Item("A")`, `Contains.Item("C")` | `Is.EqualTo(new[] { "A", "C" })` |
| M06 | `GreaterThanOrEqualTo(1)` | `Is.EqualTo(1)` for InfoFields, `Is.EqualTo(2)` for FormatFields |
| M07 | `Contains.Item("Sample1")` | `Is.EqualTo(new[] { "Sample1", "Sample2" })` |
| M08 | `Does.Contain("Depth")` | `Is.EqualTo("Total Depth")` |
| M18 | No count check | Added `Has.Count.EqualTo(2)` |
| M22 | No count check | Added `Has.Count.EqualTo(2)` |
| M40 | `Contains.Item` per filter | `Is.EqualTo(new[] { "LowQual", "LowCov" })` |
| M42 | First record only (Chrom, Pos, Ref) | All records with Chrom, Pos, Ref, Alt[], Filter[] |
| S04 | `Does.Contain` (3 strings) | Exact line-by-line verification (5 lines) |

---

## Definition of Done

- [x] Evidence documented with sources
- [x] Algorithm documentation created
- [x] TestSpec with Must/Should/Could categories
- [x] Existing tests audited
- [x] Missing tests added (C01, C02)
- [x] Weak tests strengthened (11 tests)
- [x] Duplicate tests removed (1 test)
- [x] Theory compliance verified
- [x] All 74 tests pass
- [x] Zero deviations from spec

## Conformance (review 2026-09, B20)

`Unit/IO/VcfParserSpecConformanceTests.cs` and `Seqeron.Mcp.Parsers.Tests/VcfSpecConformanceTests.cs` lock:
spec §1.1 example statistics (bcftools stats), htslib allele types, any-ALT type filters, Ti/Tv exclusions, all
transition/transversion pairs, htslib genotype classes, AC/AN, case sensitivity, VCF float forms, POS domain,
symbolic lengths, missing AD, header without `#CHROM`, meta-line round trip and modification, sample-less record
output, QUAL precision, gzip input, SequenceIO delegation.

## Audit R1-WP4 (B20): region overlap, percent encoding, validation

`Unit/IO/VcfParserRegionAndValidationTests.cs` and `VcfFilter_Region_*` (MCP) lock: `FilterByRegion` in the three
`--regions-overlap` modes and `GetRecordEnd` (bcftools / pysam 1.24 values: REF, END, SVLEN, gVCF LEN), the VCF
4.3 §1.2 percent table (single pass, split before decode, values stored encoded), and `Validate` (every
diagnostic kind with its htslib accept/reject flag, conformant lines without diagnostics, leading phase by
version).

## Audit R1-WP7: BGZF, BCF2, tabix / CSI (BinaryVariantReaderTests)

Fixtures `TestData/Htslib` and expected values from htslib / bcftools 1.24 (pysam 0.24.1).

| Test | Checks |
|------|--------|
| `BcfReader_TextOfHeaderAndRecords_EqualsBcftoolsView` | header and 2510 record lines equal `bcftools view`, IDX gap |
| `ParseFile_Bcf_EqualsVcfParserOnBcftoolsViewText` | records and header equal `VcfParser` on that text |
| `BcfReader_Float_IsWrittenAsHtslibWritesIt` (18) | `kputd` formatting, missing |
| `BcfReader_Genotype_SpecEncodingExamples` (5) | VCF 4.3 §6.3.3 GT encodings |
| `BcfReader_TypedValues_...` | INT16/INT32, MISSING, END_OF_VECTOR, long string, Flag as INT8 |
| `BcfReader_MalformedInput_ThrowsInvalidData` | version, magic, contig, dictionary key, truncation, sample count |
| `IndexedVcfReader_Query_EqualsBcftoolsViewRegions` (2), `..._WholeContigs_...` | `bcftools view -r` on BCF and VCF.gz |
| `TabixReader_Query_EqualsHtslib` (4), `..._HeaderLines_...` | BED (tbi), GFF (csi), SAM, generic with skipped line |
| `TabixIndex_Load_ReadsTabixAndCsiLayouts` | index layout, wrong index kinds, missing index |
| `BgzfReader_...` (2) | virtual offsets, EOF marker, CRC, truncation, plain gzip rejected |

## Audit R2-WP3 tests

`VcfParser_HeaderValidation_Tests`: VCF 4.3 §1.4-1.5 header rules, verdicts checked with EBI vcf-validator 0.10.2.

## Audit R2-WP4 tests

`BinaryWriterTests` (BGZF blocks and EOF marker; TBI/CSI equal to htslib's; BCF bytes of `bcftools view`; unsorted, TBI-limit and undeclared-name errors); MCP `BinaryWriteToolTests`.

## Audit R3-WP1: file and record rules of `Validate`

`Unit/IO/VcfParser_FileRecordRules_Tests.cs` (verdicts from VCF 4.3 §1.2/§1.6 and EBI vcf-validator 0.10.2):
empty file; missing final newline; lone CR and control characters (4.3+); BOM (UTF-8, gzip, UTF-16) and
non-UTF-8 bytes through `ValidateFile`; unsorted POS and split CHROM blocks (`<1>` = `1`); repeated ALT, ALT =
REF, repeated variant (symbolic alleles exempt); AF, GP, CNP in [0, 1] (GP not for 4.2); INFO CIGAR syntax.
`Unit/Core/CigarTests.cs`: the SAM CIGAR grammar, 28-bit lengths, clip placement, query/reference lengths.


## Audit R3-WP3: version-dependent rules of `Validate`

`Unit/IO/VcfParser_VersionRules_Tests.cs`: reserved definitions of 4.1-4.4 and FORMAT Number P/LR/M; assembly /
pedigreeDB URLs, META, SAMPLE, PEDIGREE, ALT subtype prefixes; VCF 4.4 SVLEN, SVCLAIM, intervals, tandem repeats,
CICN and PSL/PSO. Verdicts equal EBI vcf-validator 0.10.2 except RUS alphabet, CIRB/CIPOS/CIEND bounds and PS with
PSL, which the 4.4 text requires and that tool accepts.

## Truncated input and reserved values (F131-F136)

- `CompressedInput_Truncation_Tests`: every file reader (VCF, BCF, FASTA, FASTQ, GFF, BED, GenBank, EMBL, indexed
  readers, tabix index, bigBed) reads whole gzip / BGZF input and raises `InvalidDataException` on cuts at several
  offsets, a wrong CRC, trailing data and corrupt blocks.
- `VcfParser_ReservedValueRules_Tests`: SVTYPE, SVLEN before 4.4, AA / INFO characters, END, VCF 4.5 definitions
  and local alleles.
- `VcfParser_BaseModification_Tests` (F137): VCF 4.5 `Number=M` counts (the specification's four example records and
  its counting rules), GT requirement, 0..1 fractions, ID suffix.
