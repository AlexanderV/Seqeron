# VCF Parsing

| Field | Value |
|-------|-------|
| Algorithm Group | FileIO |
| Test Unit ID | PARSE-VCF-001 |
| Related Projects | N/A |
| Implementation Status | Complete |
| Last Reviewed | 2026-12-23 |

## 1. Overview

VCF parsing reads Variant Call Format records and their header metadata for genomic variation exchange.[1][2] In this repository, `VcfParser` parses VCF content from files and strings, optionally returns a structured header, classifies variants, filters records, inspects genotype/sample fields, computes summary statistics, calculates transition/transversion ratios, writes records, and exposes INFO helpers. The implementation follows the VCF text model closely for common workflows, and, like htslib, keeps INFO/FORMAT values as written; percent decoding and VCF 4.3 validation are opt-in (4.4, 4.5).[1]

## 2. Scientific / Formal Basis

### 2.1 Domain Context

VCF is a tab-delimited text format with a metadata header section and a data section containing one record per variant locus.[1][2] Header lines beginning with `##` declare file format and structured metadata such as INFO, FORMAT, and FILTER fields. The `#CHROM` header line defines the fixed data columns and optional sample columns.[1]

### 2.2 Core Model

Representative header lines preserved from the current document are:[1]

```text
##fileformat=VCFv4.3
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FILTER=<ID=q10,Description="Quality below 10">
#CHROM  POS  ID  REF  ALT  QUAL  FILTER  INFO  FORMAT  Sample1
```

VCF data columns are:[1][2]

| Column | Name | Type | Description |
|--------|------|------|-------------|
| 1 | `CHROM` | string | Chromosome identifier |
| 2 | `POS` | integer | 1-based position |
| 3 | `ID` | string | Variant identifier or `.` |
| 4 | `REF` | string | Reference allele |
| 5 | `ALT` | string | One or more alternate alleles |
| 6 | `QUAL` | float or `.` | Quality score |
| 7 | `FILTER` | string | Filter state |
| 8 | `INFO` | string | INFO annotations |
| 9 | `FORMAT` | string | Optional sample format layout |
| 10+ | `SAMPLE` | string | Optional sample values |

Genotype notation preserved from the current document is:[1]

| Notation | Meaning |
|----------|---------|
| `0/0` | Homozygous reference |
| `0/1` | Heterozygous |
| `1/1` | Homozygous alternate |
| `1/2` | Heterozygous with two alternate alleles |
| `./.` | Missing genotype |
| `0|1` | Phased heterozygous |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `POS` is 1-based | VCF coordinates are 1-based by specification.[1] |
| INV-02 | VCF data lines have at least 8 mandatory columns | The first 8 columns are fixed in the format.[1] |
| INV-03 | `PASS` and `.` represent different FILTER states | `PASS` means filters passed, while `.` means no filters were applied.[1] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `filePath` | `string` | required | Path passed to `ParseFile(...)` or `ParseFileWithHeader(...)` | A missing file throws `FileNotFoundException` / `DirectoryNotFoundException`; an empty path throws `ArgumentException` |
| `[Parse] content` | `string` | required | VCF text passed to `Parse(...)` | Null or empty input yields no records |
| `[ParseWithHeader] content` | `string` | required | VCF text passed to `ParseWithHeader(...)` | Null input throws; empty content yields a default header and no records |
| `records` | `IEnumerable<VcfRecord>` | required | Parsed records used by filters and statistics helpers | Enumeration may be traversed multiple times |
| `header` | `VcfHeader?` | optional | Header passed to writing helpers | Defaults to `VCFv4.3` output when omitted |
| `sampleIndex` | `int` | required | Sample index passed to genotype helpers | Out-of-range access yields null or false |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Chrom` | `string` | Chromosome identifier |
| `Pos` | `int` | 1-based variant position |
| `Id` | `string` | Parsed variant identifier |
| `Ref` | `string` | Reference allele |
| `Alt` | `string[]` | Alternate alleles |
| `Qual` | `double?` | Parsed quality score |
| `Filter` | `string[]` | Parsed filter values |
| `Info` | `IReadOnlyDictionary<string, string>` | INFO key/value pairs, with flags stored as `true` |
| `Format` | `string[]?` | Sample field layout |
| `Samples` | `IReadOnlyList<IReadOnlyDictionary<string, string>>?` | Sample dictionaries keyed by FORMAT entries |
| `VcfHeader` | `VcfHeader` | Structured `fileformat`, INFO, FORMAT, FILTER, sample names, and other metadata |

### 3.3 Preconditions and Validation

`Parse(...)` returns no records for null or empty content. `ParseWithHeader(...)` requires non-null content; empty content yields a default `VCFv4.3` header with no records, while null content throws during reader construction. `ParseFile(...)` and `ParseFileWithHeader(...)` throw for a missing or empty path (3.1). A data line is rejected when it has fewer than 8 tab-separated columns or when `POS` is not an integer. `QUAL` becomes `null` when its value is `.`, `FILTER` becomes an empty array when its value is `.`, and INFO flags without `=` are stored as `"true"`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Read header metadata lines beginning with `##`.
2. Parse structured INFO, FORMAT, and FILTER metadata and capture other `##` lines as raw metadata.
3. Parse the `#CHROM` line to determine sample names.
4. Split each data line on tabs and parse the first 8 mandatory columns.
5. Parse optional FORMAT/sample columns when sample names are available.
6. Expose classification, filtering, genotype, statistics, Ti/Tv, writing, and INFO helper operations over the parsed records.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

Variant classification preserved from the current document and aligned to repository behavior is:

Allele types follow htslib `bcf_set_variant_type` (used by `bcftools view -v` / `stats`): after `*`, `.`,
symbolic and breakend forms, the bases shared by REF and ALT at the start and end are ignored (case-insensitive).

| Type | Condition | Example |
|------|-----------|---------|
| `SNP` | one substituted base remains | `A>G`, `AT>GT`, `TA>TG` |
| `MNP` | several substituted bases, equal length | `AC>GT` |
| `Insertion` | REF is consumed, ALT adds bases | `A>ATG`, `GTC>GTCT` |
| `Deletion` | ALT is consumed, REF has extra bases | `ATG>A`, `GTC>G` |
| `Complex` | any other sequence change (htslib "other") | `A>TG`, `ACG>TG`, `AT>G` |
| `Symbolic` | `*`, `<ID>`, mate or single breakend | `<DEL>`, `G]17:198982]`, `A.` |
| `Reference` | no variation: `.`, ALT = REF, `<*>`, `<NON_REF>` | `T>.` |

Record-level predicates and filters (`IsSNP`, `IsIndel`, `FilterByType`) match **any** ALT allele, and
`CalculateStatistics` counts a record once under every type among its alleles, as `bcftools stats` does.

`GetVariantLength` is |len(ALT) - len(REF)| for sequence alleles; for symbolic/breakend alleles it is |SVLEN| of
the allele, else (single-ALT `<ID>` record) `END - POS`, else 0 (also for `*` and reference alleles).

Ti/Tv uses the canonical `SubstitutionClassifier` (Core) on the differing base of every SNP allele:

$$
Ti/Tv = \frac{count(AG, GA, CT, TC)}{count(AC, CA, AT, TA, GC, CG, GT, TG)}
$$

N and other ambiguity symbols are neither (as `bcftools stats`); the ratio is null without transversions.
One intentional difference from bcftools 1.19: for a SNP written with padding (`TA>TG`) bcftools reads the
first base of each allele (equal, so it skips the record); here the substituted base `A>G` is classified.

Zygosity helpers follow htslib `bcf_gt_type` for any ploidy: a genotype with a missing allele is none of the
three; all alleles `0` = homozygous reference and all the same ALT = homozygous alternate (haploid calls
included, as `bcftools view -g hom`); otherwise heterozygous. A leading phasing indicator (VCF 4.4 `|0|1`) is
ignored. Allele frequency is AC/AN over called alleles, counting the called alleles of partial genotypes
(`bcftools +fill-tags`).

Region selection (`FilterByRegion`, 1-based inclusive) follows `bcftools --regions-overlap`:

| `VcfRegionOverlap` | A record is selected when | bcftools default of |
|--------------------|---------------------------|---------------------|
| `Position` (0; the overload without a mode) | `start <= POS <= end` | `view -t` |
| `Record` (1) | `POS <= end` and `GetRecordEnd >= start` | `view -r` |
| `Variant` (2) | as `Record`, with POS advanced by the leading bases REF shares (case-sensitively) with every ALT | - |

`GetRecordEnd` is htslib 1.24 `POS + rlen - 1`: the largest of `POS + len(REF) - 1`, INFO `END`,
`POS + |SVLEN|` for a symbolic `DEL`/`DUP`/`CNV`/`INV` allele (subtypes included, not `INS`) and, for `<*>` /
`<NON_REF>`, `POS + LEN - 1` over the samples' FORMAT `LEN`. `END`/`SVLEN` are read as integers whether or not a
header declares them (they are reserved keys); htslib ignores them in a file whose header omits them. For a
tabix-indexed `.vcf.gz`, bcftools 1.24 finds a `SVLEN`-only allele one base short of this end (`tbx.c` omits
the `+1` of `vcf.c` `get_rlen`); BCF/CSI and this implementation include that base, as `SVLEN` requires.

### 4.4 Percent encoding

Values stay as written (htslib/pysam do the same). `GetInfoValues` / `GetSampleValues` split a value at ','
and then decode `%3A %3B %3D %25 %2C %0D %0A %09` (VCF 4.3 §1.2; other `%` sequences are kept, one pass);
`DecodePercentEncoding` / `EncodePercentEncoding` work on single values.

### 4.5 Validation

`Validate(content)` / `ValidateFile(path)` return `VcfDiagnostic(Line, Kind, Field, SampleIndex,
RejectedByHtslib, Message)`; parsing itself is unchanged.

File (VCF 4.3 §1.2, §1.6): not empty (the `##fileformat` line is required), no byte order mark
(`ValidateFile` looks at the stored bytes, after gzip/BGZF decompression, and also reports bytes that are not
UTF-8), a line separator after the last line (vcf-validator requires it of header lines too); from VCFv4.3 only
CR+LF or LF separators and no U+0000-0008, U+000B-000C, U+000E-001F.

Records (§1.6.1): the lines of one CHROM are contiguous and POS does not decrease within it (equal positions
are allowed; `<ID>` is compared as `ID`, as vcf-validator does). Rules vcf-validator 0.10.2 enforces beyond the
text: no ALT listed twice, no ALT equal to REF, no variant repeated in a later record (CHROM, POS, REF, ALT
after trimming the shared suffix, then prefix), all compared without regard to case (§1.6.1; vcf-validator
compares bytes); symbolic `<ID>` alleles are not compared (vcf-validator only warns). INFO `AF` lies in [0, 1]
(NaN passes); `GP` and `CNP` lie in [0, 1] from VCFv4.3 (§1.6.2; 4.1/4.2 define GP as phred-scaled); each INFO
`CIGAR` value, percent-decoded, is a SAM CIGAR string (`Seqeron.Genomics.Core.Cigar`; `*` is not accepted).

Header (VCF 4.3 §1.4-1.5): `##fileformat=VCFvX.Y` first and once; `##key=value` lines, structured `<...>` lists
for INFO/FORMAT/FILTER/ALT/contig/META/SAMPLE/PEDIGREE; ID required (not for VCF 4.1/4.2 PEDIGREE, whose form is
`<Name_0=G0,...>`), unique per key and first; INFO/FORMAT start with ID, Number, Type, Description; Number (also
`P` from 4.4 and `LA`/`LR`/`LG`/`M` from 4.5 in FORMAT), Type, Flag=0, quoted Description and extra fields,
FILTER/ALT/contig ID rules, contig length and md5; one tab-delimited `#CHROM` line before the data, FORMAT plus
unique sample names, no trailing tab. EBI vcf-validator 0.10.2 accepts some of what the specification text forbids
(repeated IDs, non-zero Flag Number, contig length/md5, custom structured lines without ID, a second
`##fileformat`); these are reported.

Version-dependent header rules: reserved INFO/FORMAT definitions of the declared version 4.1, 4.2, 4.3 or 4.4
(vcf-validator's tables) and 4.5 (the specification's tables; vcf-validator does not read 4.5); `##assembly` and `##pedigreeDB` values are `scheme://…` URLs (assembly without angle
brackets; an empty authority such as `file:///x` is taken); ALT IDs and symbolic ALT alleles with a subtype (`:`)
start with DEL, INS, DUP, INV, CNV (and BND before 4.4); META (4.3+) has Number=`.`, Type=String and a
`[a, b]` Values list; SAMPLE IDs are identifiers (`[A-Za-z0-9._+-]`), with Genomes, Mixture and Description in
4.1/4.2; PEDIGREE genome names are identifiers and 4.3+ lines give Original, Father and Mother, or Name_N.

From VCFv4.4 (`InvalidStructuralVariant`, `InvalidPhasing`): INFO SVLEN present for DEL/INS/DUP/INV/CNV alleles,
equal for CNV/DEL/DUP when FORMAT CN is used; SVCLAIM D/J/DJ (required) for DEL/DUP, D for CNV, J/DJ for INS/INV,
J for breakends, `.` for other symbolic alleles; CIPOS/CIEND/CILEN/CICN two and MEINFO/METRANS four values per
ALT; CIPOS (and CIEND of SV alleles) span 0; `<CNV:TR>` needs RUS or RUL; RUS/RUL/RUC/RB have sum(RN) values, RUS
is IUPAC, RUL equals the RUS length; CIRUC/CIRB two per value, only beside a RUC/RB value, spanning 0; RUB needs
integer RUC and has their sum; FORMAT CICN only with CN; PSL `.` for unphased alleles, not together with PS;
PSO/PSQ `.` where PSL is.

Reserved values (all 4.x): INFO SVTYPE is DEL, INS, DUP, INV, CNV or BND (`.` = missing; vcf-validator rejects the
`.` too); before 4.4 INFO SVLEN, one value per ALT, equals len(ALT) - len(REF) for base alleles, is not negative
for `<INS>`/`<DUP>` and not positive for `<DEL>` (vcf-validator; `.` = missing); INFO AA has no `=` (vcf-validator's
pattern; its `,` part is Number=1); INFO values of 4.1/4.2 have no white space. END: before 4.5 it is checked as
vcf-validator does, when the record says `IMPRECISE=0` (POS + len(REF) - 1; from 4.4 only for spelled-out alleles,
symbolic ones having their own END). In 4.5 END, when present, is the maximum of the REF end, POS + |SVLEN| of
`<DEL>`/`<DUP>`/`<INV>`/`<CNV>` and POS + LEN - 1 of the `<*>` blocks; it is not checked when an allele leaves its
end open (breakend, other symbolic allele, no SVLEN or LEN). VCF 4.5 local alleles: LAA holds distinct 1-based ALT
indices, precedes every FORMAT key but GT, is given when a `Number=LA`/`LR`/`LG` field has a value, and fixes the
number of values of those fields.

VCF 4.5 base modifications (`Number=M`; keys `M<ChEBI>[ACGTUN]`, `DPM..`, `ADM..` and aliases): the ID ends with
A, C, G, T, U or N (`InvalidMetaValue`); a sample with values needs GT (`InvalidGenotype`); one value for every base
of the GT allele values, in order, that can carry the modification on either strand (U = T; N keys count both
strands of every base), where unphased repeats of an allele are counted once and missing alleles, `*` and symbolic
alleles count nothing (`ValueCount`); `M..` fractions lie in 0..1 (`ValueOutOfRange`). The count is not told, and
not checked, for reference blocks (the values cover the whole block), breakend alleles and alleles holding `N`
(for a key other than N).

Not checked: a literal `=` in an INFO value other than AA (the specification excludes it, but vcf-validator's
passing corpus has one and htslib reads it); END of precise records that do not say `IMPRECISE=0` (the same corpus
has SNVs with `END=0` and `END=2184`, and a 4.4 `<CNV:TR>` with END different from POS + SVLEN); non-ASCII INFO values are accepted as UTF-8, which vcf-validator refuses.

Not rules (no requirement in the text and none enforced by vcf-validator, or not testable): the order of META and
PEDIGREE fields (the specification's examples write `Type` before `Number` and `Mother` before `Father`, which
vcf-validator's grammar rejects; VCF 4.4 §1.4: implementations must not rely on field order); the `;`-separated
form of SAMPLE Genomes/Mixture in 4.3+ (examples only); contig URL syntax; "a precise ALT allele in an IMPRECISE
record must set CIPOS" (4.4: an allele without CIPOS is by definition imprecise). Not enforced although the 4.4
text says "must": END for `<*>` records (vcf-validator only warns and its passing corpus has records without it);
an SVLEN written as `.` is taken as present, as vcf-validator does.

Data lines: column count; CHROM, POS,
QUAL; ID and FILTER (white space, repeats, reserved `0`); REF `[ACGTNacgtn]+`; ALT bases, `*`, lone `.`,
`<ID>`, mate and single breakends; INFO/FORMAT key syntax, repeats, GT first; declaration in the header; value
count for `Number` = integer, `A`, `R`, `G` (ploidy from GT; without it, haploid or diploid count) and Flag;
value `Type` (32-bit Integer without the 8 reserved values, Float syntax of §1.3, single Character after
decoding); GT syntax and allele index (a leading phasing indicator only from VCF 4.4). A single `.` satisfies
any `Number`. `P` is the ploidy, `LA`/`LR`/`LG` follow LAA; `.` and `M` are not counted.
`RejectedByHtslib` marks the lines htslib 1.24 refuses (FORMAT number or GT it cannot read, more sample values
than keys, repeated FORMAT key, too few sample columns, fewer than 8 columns, bad POS).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `Parse` / `ParseWithHeader` | `O(n)` | `O(n)` | Linear in file text size |
| `ClassifyVariant` / `GetVariantLength` | `O(1)` | `O(1)` | Operates on one allele string |
| `FilterByChrom` / `FilterByRegion` / `FilterByQuality` / `FilterPassing` | `O(r)` | `O(m)` | `r` = number of records, `m` = matches |
| `CalculateStatistics` / `CalculateTiTvRatio` | `O(r)` | `O(1)` auxiliary | One pass over parsed records |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [VcfParser.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/VcfParser.cs)

- `VcfParser.ParseFile(string)`, `Parse(string)`, `ParseFileWithHeader(string)`, and `ParseWithHeader(string)`: Parse VCF records and optional header metadata.
- `VcfParser.ClassifyVariant(...)`, `IsSNP(...)`, `IsIndel(...)`, `GetVariantLength(...)`: Variant-type helpers.
- `VcfParser.FilterByChrom(...)`, `FilterByRegion(...)`, `FilterByQuality(...)`, `FilterPassing(...)`, `FilterByType(...)`, `FilterSNPs(...)`, `FilterIndels(...)`, `FilterByInfo(...)`: Filtering helpers.
- `VcfParser.GetGenotype(...)`, `IsHomRef(...)`, `IsHomAlt(...)`, `IsHet(...)`, `GetAlleleDepth(...)`, `GetReadDepth(...)`, `CalculateAlleleFrequency(...)`: Genotype and sample helpers.
- `VcfParser.CalculateStatistics(...)`, `CalculateTiTvRatio(...)`, `WriteToStream(...)`, `WriteToFile(...)`: Statistics and writing helpers.
- `VcfParser.GetInfoValue(...)`, `GetInfoInt(...)`, `GetInfoDouble(...)`, `HasInfoFlag(...)`: INFO access helpers.
- `VcfParser.FilterByRegion(..., VcfRegionOverlap)`, `GetRecordEnd(...)`: record-overlap selection (MCP `vcf_filter` `start`/`end`/`regionsOverlap`).
- [VcfParser.Validation.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/VcfParser.Validation.cs): `DecodePercentEncoding(...)`, `EncodePercentEncoding(...)`, `GetInfoValues(...)`, `GetSampleValues(...)`, `Validate(...)`, `ValidateFile(...)`.

### 5.2 Current Behavior

- `ParseFile` / `ParseFileWithHeader` / `ValidateFile` read plain and gzip/BGZF (`.vcf.gz`) text and BCF2 (all
  detected from the content; a BCF is read as the VCF text of 5.4). A truncated or corrupt gzip, BGZF or BCF file
  is an `InvalidDataException`, never a shorter result (see 5.4).
- The file readers stream (memory does not grow with the file size). `ParseFile` / `ParseFileWithHeader` open the
  file and raise open errors at the call (missing file, BGZF without its marker, bad BCF header); errors further on,
  truncation included, are raised during enumeration. Each enumeration reads the file anew, so do not write the
  records back over the file being read. `ValidateFile` reads line by line, once; it holds the header, the
  diagnostics and the variants at or after the current position (earlier ones go to a temporary file, read back if a
  CHROM turns out unsorted, which then costs memory in proportion to that CHROM).
- Pipes, FIFOs and `/dev/stdin` are read as files are (all path readers of FASTA, FASTQ, BED, GFF, GenBank, EMBL and
  VCF). `ParseFile` / `ParseFileWithHeader` open such a path once, so its records can be enumerated once; a second
  enumeration throws `InvalidOperationException`.
- Data lines with fewer than 8 columns or a non-integer or negative `POS` are skipped (`POS` 0 = telomere).
- `QUAL` and `GetInfoDouble` accept the VCF float forms including `INF`, `INFINITY`, `NAN`.
- INFO keys, FORMAT keys, contig names and FILTER identifiers are case-sensitive.
- A header without a `#CHROM` line keeps the first data line. Quoted header values honour `\"` and `\\`.
- `VcfHeader.MetaLines` keeps every `##` line (repeated `##contig`, `##ALT`, extra attributes such as `Source`);
  `OtherMetadata` holds the last value per key. The writer emits all meta lines, regenerating only those whose
  header field was changed.
- The writer prints `QUAL` at full precision, writes `.` for FORMAT/sample columns of a record without
  genotypes when the file has sample columns (as pysam), and keeps `key=true` for INFO keys the header declares
  with a value type. Output is UTF-8 without a byte order mark.

### 5.3 Conformance to Theory / Spec

Parsing, header handling, allele typing, genotype classes, AC/AN, statistics and Ti/Tv were checked against the
VCF v4.3 specification, bcftools 1.19 / htslib and pysam 0.24.1.

**Lenient parsing (as htslib/pysam, which keep the text):** the parser exposes values as written, without
decoding or checking them; use 4.4 and 4.5 for decoded values and conformance. Unlike htslib it also keeps the
lines flagged `RejectedByHtslib` (other than those it skips, 5.2). Region modes and `GetRecordEnd` were checked
against bcftools/pysam 1.24, validation against EBI vcf-validator 0.10.2 and htslib 1.24. Callers must not put
tab or newline characters into record fields they write (encode them, 4.4).

### 5.4 Binary and indexed access (BGZF, BCF2, tabix, CSI)

Truncated input (all file readers, `CompressedTextInput`): a gzip member must end with its CRC-32 and ISIZE and
nothing but another member or zero padding may follow (`gzip -dc`). A BGZF file is read block by block through
`BgzfReader`, which verifies a block before it hands out its bytes, and must end with the end-of-file marker block
(SAMv1 4.1.2), as `bcftools view` and pysam require; `bgzip -t`, `gzip -t` and `tabix` accept a file cut on a block
boundary. `IndexedVcfReader` and `TabixReader` look for the marker when they open.

Input that cannot seek is read front to back: plain text and BGZF are streamed (a missing end-of-file marker is
reported when the end is reached, not at open, and BGZF errors do not name the file), other gzip input is first
copied to a temporary file (deleted on close) and verified there. `IndexedVcfReader`, `TabixReader`,
`BigBedReader` and `BgzfReader.SeekVirtual` need a seekable file.

| Type | Purpose |
|------|---------|
| `BgzfReader` | BGZF stream (SAM specification): per-block CRC-32/length check, virtual offsets (`VirtualPosition`, `SeekVirtual`), `ReadLine`, `HasEofMarker` |
| `BcfReader` | sequential BCF2.2 (BGZF, gzip or uncompressed): `Header`, `HeaderText`, `Contigs`, `ReadRecords`, `ReadVcfLines` |
| `TabixIndex` | `.tbi` and `.csi` (tabix.tex, CSIv1.tex): layout, names, `GetChunks` |
| `TabixReader` | region queries returning the lines of a BGZF VCF, BED, GFF, SAM or generic file, as `tabix` (htslib 1.24 `tbx.c`) |
| `IndexedVcfReader` | region queries returning `VcfRecord`s from `.vcf.gz` (tbi/csi) or `.bcf` (csi), as `bcftools view -r` |

- **BCF decoding** turns each record into the VCF line htslib 1.24 `vcf_format` writes (number formatting of
  `kputd`, missing / END_OF_VECTOR values, GT including the VCF 4.4 prefixed phasing) and parses it with
  `VcfParser`; the header is the stored text without `IDX`, parsed by `VcfParser`. Records therefore equal those
  of the `bcftools view` text. They need not equal those of the VCF the BCF was made from: BCF keeps floats in
  single precision (printed with 6 significant digits). A header `Flag` written with a value (the specification's
  recommended INT8 1) is read as a flag.
- **Region queries** are 1-based inclusive. `IndexedVcfReader` selects by record overlap: `GetRecordEnd` for
  VCF.gz, the stored `rlen` for BCF. A `POS=0` record is in no region (htslib).
- **Differences from htslib 1.24, both for symbolic alleles with `SVLEN`** (VCF.gz only):
  `tbx.c` ends a `SVLEN`-only allele one base early; `vcf.c` `get_rlen` tests the wrong byte of its allele bitmap
  for `ALT` numbers 8 and above (`SVLEN=.,.,.,.,.,.,.,500` with `<DEL>` as the eighth ALT gives `rlen` 1, seven
  ALTs give 501). `IndexedVcfReader` follows the specification on VCF.gz. A BCF carries htslib's `rlen`, which
  is used as stored (as `bcftools` does), and the index is built from it.
- A record can only be found through the bins its indexer put it in: an index written by an older htslib that
  ignores `SVLEN` (e.g. `tabix` 1.19) does not reach such a record beyond its `REF`/`END` span.
- **MCP:** `bcf_read`, `vcf_query_region`, `tabix_query` (file paths); writers `bgzf_compress`, `tabix_index`,
  `bcf_write`.
- **BGZF writing** (`BgzfWriter`, SAMv1 §4.1): blocks of 0xff00 input bytes with the `BC` subfield and the
  28-byte EOF marker, as `bgzip`; the deflate bytes differ from zlib's.
- **Index writing** (`TabixIndexWriter.Build` / `BuildBcf`): a port of htslib `hts_idx_push` / `hts_idx_finish`
  and `tbx_index` / `bcf_index` (TBI and CSI). Contents equal htslib's (htslib writes bins in hash order). The
  input must be BGZF, each sequence contiguous and sorted; TBI is limited to positions below 2^29.
- **BCF writing** (`BcfWriter`): the encoding of htslib `vcf_parse` (header with `PASS` first and `IDX`, smallest
  integer types, missing / END_OF_VECTOR, GT with VCF 4.4 phasing, `rlen` of `get_rlen`); uncompressed bytes equal
  `bcftools view -Ob/-Ou` for valid input. Undeclared contig, FILTER, INFO or FORMAT names are errors (htslib
  adds them to the header with a warning). Writing from `VcfRecord` cannot keep a value-less non-Flag INFO key
  (the record model stores it as `true`); `WriteVcfLine` keeps the text.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Null or empty content in `Parse(...)` | Returns no records | Explicit early-return guard |
| Empty content in `ParseWithHeader(...)` | Default header, no records | Nothing to read |
| Null content in `ParseWithHeader(...)` | Throws | `StringReader` requires non-null content |
| Missing `QUAL` (`.`) | `null` | VCF missing value |
| Missing `FILTER` (`.`) | Empty array | Distinct from `PASS` |
| Fewer than 8 columns, non-integer or negative `POS` | Line skipped | Structural validation |
| INFO flag without `=` | Value `true` | Flag representation |
| `AD` = `.` | `GetAlleleDepth` returns null; partial missing entries are null in `GetAlleleDepthValues`, 0 in `GetAlleleDepth` | No fabricated depth |

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests: [VcfParserTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/VcfParserTests.cs)
- Binary/indexed readers: [BinaryVariantReaderTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/BinaryVariantReaderTests.cs)
- Binary/index writers: [BinaryWriterTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/BinaryWriterTests.cs)
- Related tests: [VcfParseTests.cs](../../../tests/Seqeron/Seqeron.Mcp.Parsers.Tests/VcfParseTests.cs), [VcfUtilityTests.cs](../../../tests/Seqeron/Seqeron.Mcp.Parsers.Tests/VcfUtilityTests.cs)
- Test specification: [PARSE-VCF-001.md](../../../tests/TestSpecs/PARSE-VCF-001.md)

## 8. References

1. SAMtools. HTS-specs: VCF Specification. https://samtools.github.io/hts-specs/
2. Wikipedia contributors. Variant Call Format. Wikipedia. https://en.wikipedia.org/wiki/Variant_Call_Format
3. htslib `vcf.c` (`bcf_set_variant_type`), `vcfutils.c` (`bcf_gt_type`); bcftools `vcfstats.c` (`do_snp_stats`). https://github.com/samtools/htslib , https://github.com/samtools/bcftools
