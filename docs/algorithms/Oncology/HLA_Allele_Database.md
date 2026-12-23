# IPD-IMGT/HLA Allele Database Reader, Resolution Reduction and Group Lookup

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology / HLA genotype resources (input layer of neoantigen and HLA typing) |
| Test Unit ID | HLA-DB-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production for the file readers, reduction and group lookup; Simplified for the pseudosequence hook (single A*02:01 reference, 5.3) |
| Last Reviewed | 2026-12-23 |

> Research-grade, alpha, not for clinical or diagnostic use. No IPD-IMGT/HLA data is bundled: the caller supplies the release files (CC BY-ND licence, cite the release).

## 1. Overview

`HlaAlleleDatabase` reads the files of an **IPD-IMGT/HLA** release that the caller provides (`release_version.txt`, `Allelelist.txt`, `wmda/hla_nom.txt`, `wmda/hla_nom_g.txt`, `wmda/hla_nom_p.txt`, the protein / coding / genomic FASTA files, the EMBL flat file `hla.dat` and `md5checksum.txt`) [1][2][3] and assembles them into a lookup object: allele by accession or name, the **G group** and **P group** of an allele, group membership, ambiguity resolution of a typing, and the protein / CDS / genomic sequence of each allele. It also reduces an allele name to 2, 3 or 4 fields (WHO nomenclature [5]) and derives the 37-residue MHC class I pocket **pseudosequence** that MHCflurry uses [7]. Everything is specification-driven file parsing plus one alignment; nothing is downloaded, written or timed. The reader is the data layer that HLA typing and the neoantigen predictors need to resolve an allele to a protein.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

IPD-IMGT/HLA is the curated sequence database of the human major histocompatibility complex; each allele has an accession (`HLA00001`) and a WHO name `GENE*F1:F2[:F3[:F4]][suffix]` whose fields mean protein type, subtype, synonymous coding change and non-coding change, and whose optional suffix N, L, S, C, A or Q reports expression (null, low, secreted, cytoplasm, aberrant, questionable) [5]. A **G group** collects alleles with identical nucleotide sequence over the peptide-binding exons (exons 2 and 3 for class I, exon 2 for class II) and is written `A*02:01:01G`; a **P group** collects alleles with identical protein sequence over the same domain and is written `A*02:01P` [4][5]. Release 3.66.0 has 47 424 alleles, 793 coded G groups and 1580 coded P groups [1][4].

### 2.2 Core Model

1. **Release identity** [1]: `release_version.txt` and every list file start with six `#` lines (`file`, `date`, `version`, `origin`, `repository`, `author`); the release number is `1000·major + 10·minor + patch` of `IPD-IMGT/HLA M.m.p` (3.44.0 → 3440, 3.66.0 → 3660). Files before 3.32.0 have no header.
2. **Allelelist.txt** [1]: CSV `AlleleID,Allele`, names without the `HLA-` prefix, MICA/MICB/HFE with a three-digit first field and one-field names, long fields such as `A*01:1040`.
3. **Group files** [4]: `GENE*;member/member/...;code`. Members are written without the gene in the 2-, 3- or 4-field form in which the allele is named, with an optional suffix letter. The code is empty for an allele that is in no multi-allele group. **Null alleles are members of G groups and never of P groups.** "Following the modification or deletion of an allele sequence an allele may be removed from a G or P group ... If the allele that the group was initially named after is removed from the group, the group will retain the original name": the code is therefore **read from the file, never recomputed** from the first member [4].
4. **hla_nom.txt** [4]: six `;` fields, locus (with `*` for an allele row), name, date assigned `yyyyMMdd`, date deleted, identical-to / renamed-to, reason.
5. **FASTA** [1]: header `>HLA:<id> <name> <length> bp`, 60-column lines; the protein file also labels its amino-acid count `bp`.
6. **hla.dat** [2]: an EMBL entry per allele: `ID` (accession, `SV`, length), `DE`, the `FT` feature table with the key from column 6 and the text from column 22 (the real file, not the Manual's column 26), `CDS` as `join(a..b,...)` with `<` / `>` partial markers, `/codon_start`, `/pseudo`, `/partial`, multi-line `/translation`, and the lower-case `SQ` block closed by `//`. 198 of the 47 622 entries of 3.66.0 are deleted-allele stubs (`0 BP.`, no sequence, free-text `DE`).
7. **Resolution reduction** [5][6]: the first k fields; the expression suffix belongs to the specific allele (see ASM-02). py-ard `lgx` of `A*01:01:01:02N` is `A*01:01` [6].
8. **Pseudosequence** [7][8]: the residues of the HLA-A*02:01 mature chain at 37 alignment columns. The 34 NetMHCpan contact positions (7, 9, 24, 45, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84, 95, 97, 99, 114, 116, 118, 143, 147, 150, 152, 156, 158, 159, 163, 167, 171) are listed in the MHCflurry source [7]; the bundled 37-residue table adds 91, 102 and 199, found by the derivation in the Evidence file [9]. Positions are columns of an alignment, so an insertion or deletion shifts them, and a gap is written `X` [7].
9. **Checksum** [1]: `MD5 (name) = <32 hex>`; the digest guards a download, it is not a security measure.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Lookups accept `HLA-` prefixed, mixed-case and padded names, although the list files never write the prefix (TestSpec A1); the match is still exact on the full name, a two-field truncation is not an allele | A caller who relies on the prefix to tell HLA genes from MICA/TAP finds both under the list form |
| ASM-02 | Reduction drops the suffix when the name is shortened (`A*90:01:01:02N` at 2 or 3 fields) and keeps it when the name is not shortened (at 4 fields; `B*91:02:01Q` at 3) (TestSpec A2; no source mandates either) | A caller who needs the expression status of a reduced name must read the suffix of the full allele, `HlaAllele.Suffix` |
| ASM-03 | The pseudosequence is the alignment of the protein to one A*02:01 precursor, not the clustal multiple alignment MHCflurry used (TestSpec A3) | A few partial or aberrant proteins differ (5.4); 11 142 of 11 594 real class I alleles equal the bundled table |
| ASM-04 | List-form names are parsed with `OncologyAnalyzer.ParseHlaAllele`, as written and else with `HLA-` prepended (TestSpec A4) | A gene unknown to that parser is rejected; all 47 424 names of 3.66.0 parse |
| ASM-05 | An allele in no group, and a null allele for P, is returned as itself by `ReduceToGroup` / `ResolveTyping`, like py-ard (TestSpec A5) | A caller who wants "no group" reads `GetGGroup` / `GetPGroup`, which return null |
| ASM-06 | Malformed input raises `FormatException` whose message contains `line N` (1-based), an unknown allele in a typing `KeyNotFoundException`; the sources specify no error behaviour (TestSpec A6) | none on valid input |
| ASM-07 | CRLF input is accepted and parses like LF (TestSpec A7); the files are LF text | none |
| ASM-08 | Sequences are returned upper-case although `hla.dat` is lower-case (TestSpec A8) | none |
| ASM-09 | When a FASTA collection is passed to `Build` it is the only source of that kind of sequence; a null collection is filled from `hla.dat` (translation, joined CDS, SQ block) | A record missing from a supplied FASTA has a null sequence even if `hla.dat` has one |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `ReleaseNumber = 1000·major + 10·minor + patch` of `Version` | README "Versioning" [1] |
| INV-02 | A parsed list entry round-trips: `Gene*Fields joined by ':'` plus the suffix letter equals the listed name | name grammar [5] |
| INV-03 | `ReduceResolution(n, k)` has `min(k, fieldCount)` fields, its fields are a prefix of the allele's fields, and it is idempotent; `Reduce(Reduce(n,3),2) = Reduce(n,2)` | field structure [5] |
| INV-04 | A suffix is retained iff the reduction does not shorten the name | ASM-02 |
| INV-05 | Every group code returned is the literal third field of a file line that lists the allele | retention rule [4] |
| INV-06 | A null allele has a G group when the file lists it and never a P group | [4] |
| INV-07 | `GetGroupMembers(code)` equals the alleles whose `GetGGroup` / `GetPGroup` is `code` | built from the same lines |
| INV-08 | A live `hla.dat` entry with a `/translation` has a protein record of the same AlleleID with the same sequence, and the standard-code translation of its CDS equals both | [1][2], NCBI table 1 |
| INV-09 | `GetCdsSequence` of a live entry equals its `hla_nuc` record; a complete CDS has a multiple of 3 nucleotides | [1][2] |
| INV-10 | `IsStub ⇔ DeclaredLength = 0 ⇔ no CDS`, and stubs are never in `Allelelist` | [2] |
| INV-11 | `DerivePseudosequence` returns one character per position; the reference maps to itself without `X` | alignment of a sequence to itself |
| INV-12 | LF and CRLF text parse identically | ASM-07 |
| INV-13 | No parser touches a path, the network or the clock | readers only (CC BY-ND [3]) |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `reader` | `TextReader` | required | the text of one release file | LF or CRLF; `#` header optional except for `ParseReleaseHeader` |
| `alleleName` / `name` | `string` | required | `A*02:01:01:01`, `HLA-A*02:01`, any case | full WHO name; a G or P code is not an allele name |
| `fields` | `int` | required | fields to keep in `ReduceResolution` | 2 to 4 |
| `kind` | `HlaGroupKind` | required | `G` or `P` | defined enum value |
| `typing` | `string` | required | `A*02:01/02:02` | `/` separated; later alternatives may omit the gene |
| `protein`, `referenceProtein` | `string` | required | precursor sequences (signal peptide included) | non-empty; the reference holds `referenceSignalLength + max(position)` residues |
| `referenceSignalLength` | `int` | 24 | signal peptide of the reference (HLA-A*02:01) | at least 0 |
| `positions` | `IReadOnlyList<int>` | `PseudosequencePositions37` | mature reference positions to read | each at least 1, at least one |
| `fileName`, `content`, `checksums` | `string`, `Stream`, dictionary | required | digest check | `content` read from its position to the end |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `HlaReleaseInfo` | `(Version, ReleaseNumber, Date?, Header)` | header lines as key to value; unknown keys kept |
| `HlaAlleleListEntry` | `(AlleleId, Name, HlaAllele Allele)` | `Allele` is the ONCO-HLA-001 parsed allele (gene, fields, suffix) |
| `HlaGroupLine` | `(Gene, Members, GroupCode?)` | `Gene` without `*`; null code = ungrouped |
| `HlaNomenclatureLine` | `(Locus, Name, DateAssigned, DateDeleted?, IdenticalOrRenamedTo?, Reason?, IsAlleleRow)` | names verbatim, including legacy six-digit |
| `HlaSequenceRecord` | `(AlleleId, Name, DeclaredLength, Sequence)` | upper-case residues, declared length not enforced |
| `HlaDatEntry` | `(AlleleId, SequenceVersion, DeclaredLength, Description, AlleleQualifier?, IsStub, Cds?, Translation?, Sequence, Features)` | `HlaCds(Segments, IsPartial5, IsPartial3, CodonStart, IsPseudo)` with 1-based inclusive segments; `HlaDatFeature(Key, Location, Start, End, Qualifiers)` |
| `HlaAlleleDatabase` | `Records`, `StubIds`, `TryGetAllele`, `Find`, `GetGGroup`, `GetPGroup`, `GetGroupMembers`, `ReduceToGroup`, `ResolveTyping` | group codes are `GENE*code` as in the file |
| `GetCdsSequence` / `TranslateCds` | `string` / `string?` | joined CDS (empty for a stub); protein before the first stop, null for a stub |
| `DerivePseudosequence` | `string` | one character per position, `X` for a gap or an uncovered position |

### 3.3 Preconditions and Validation

A null reader or argument raises `ArgumentNullException`; an empty or blank name or typing `ArgumentException`; `fields` outside 2..4 `ArgumentOutOfRangeException`; an unparsable name, a G or P code passed as an allele, a malformed line, a duplicate AlleleID or name in `Build`, an unterminated `hla.dat` entry or a digest that is not 32 hex characters `FormatException` (the file-line errors name `line N`). An allele that is neither in the list nor in a group file raises `KeyNotFoundException` in `ReduceToGroup` and `ResolveTyping`; a miss in `TryGetAllele` / `Find` is `false` / `null`. `ParseFasta` and `ParseDat` are lazy: argument errors surface at the call, format errors on enumeration.

## 4. Algorithm

### 4.1 High-Level Steps

1. **Lines.** Every parser reads lines with a counter, so that an error names the 1-based line including the header lines.
2. **Header.** The leading `#` lines become the `key: value` header; the date is `yyyy-MM-dd`, the release number follows INV-01.
3. **Tables.** The list, group, nomenclature and checksum files are split on `,` / `;` / `/` with exact field counts; the FASTA reader concatenates the lines of a record and yields it at the next header.
4. **hla.dat.** An entry is built line by line: the `ID` regex gives accession, `SV` and length; `FT` lines starting at column 6 open a feature, lines from column 22 continue it (a `/name=value` line opens a qualifier, an odd number of quotes keeps it open until the closing quote, anything else before the first qualifier extends the location); the `SQ` block is collected as letters. At `//` the location of the first `CDS` is parsed (`join`, `order`, `<`, `>`), checked against the sequence, and the entry is yielded. `GetCdsSequence` cuts and joins the segments; `TranslateCds` drops `codon_start − 1` bases and translates with the standard code up to the first stop through `Translator`.
5. **Build.** One record per list row; the group files give `GENE*member → code` maps (a member in two coded groups of one file is an error) and the code → members map; sequences come as in ASM-09.
6. **Pseudosequence.** Align `protein` to `referenceProtein` globally (4.2), map every reference residue to the aligned query residue or none, and read the wanted positions as `referenceSignalLength + position − 1`.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

Alignment: Gotoh dynamic programme over three states (match, reference against gap, query against gap), BLOSUM62 scores from `ProteinAligner.Score`, a gap of length k costs 10 + (k − 1), gaps at either end of the alignment cost 0, the traceback prefers the diagonal, then extension. This is the model of the Biopython `PairwiseAligner` (`mode='global'`, `open_gap_score=-10`, `extend_gap_score=-1`, `end_gap_score=0`) [8][9]. The 37 positions are in 2.2 item 8 and `PseudosequencePositions37`.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Parsers | O(file size) | O(output) for list parsers; O(entry) for `ParseDat` | `ParseDat` yields each entry at its `//` line |
| `Build` | O(A + sequences) | O(A + sequences) | A alleles |
| Lookup, group, reduction | O(1) expected / O(fields) | O(1) | dictionaries |
| `DerivePseudosequence` | O(n·m) for protein lengths n, m (~365 × 365) | O(n·m) integers | three score matrices |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [HlaAlleleDatabase.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/HlaAlleleDatabase.cs) (build, lookup, groups, reduction, checksums), [HlaAlleleDatabase.Parsers.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/HlaAlleleDatabase.Parsers.cs) (header, list, group, nomenclature, FASTA), [HlaAlleleDatabase.Dat.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/HlaAlleleDatabase.Dat.cs) (hla.dat, CDS, translation), [HlaAlleleDatabase.Pseudosequence.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/HlaAlleleDatabase.Pseudosequence.cs), [HlaAlleleDatabase.Records.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/HlaAlleleDatabase.Records.cs) (result types and `HlaGroupKind`).

- `HlaAlleleDatabase.ParseReleaseHeader / ParseAlleleList / ParseGroupFile / ParseNomenclature / ParseFasta / ParseDat / ParseChecksumFile / VerifyChecksum`
- `HlaAlleleDatabase.GetCdsSequence / TranslateCds / ReduceResolution (string, HlaAllele) / PseudosequencePositions37 / DerivePseudosequence / Build`
- instance: `TryGetAllele / Find / GetGGroup / GetPGroup / GetGroupMembers / ReduceToGroup / ResolveTyping / Records / StubIds`

### 5.2 Current Behavior

`Seqeron.Genomics.IO` is already referenced by the project (no new reference, no cycle), but the unit keeps minimal line readers of its own: every parser then shares one error contract (`line N`, header lines counted), `ParseDat` yields each entry at its `//` line without reading ahead, and the IPD-IMGT/HLA-specific tokens (`SV` in the `ID` line, the `bp` label of protein FASTA) need no change to a general parser owned by another unit. Translation goes through `Translator`, the allele grammar through `OncologyAnalyzer.ParseHlaAllele`, BLOSUM62 through `ProteinAligner.Score`. A group is indexed by upper-case `GENE*member`, so lookup is case-insensitive and the `HLA-` prefix is dropped (ASM-01). `ReduceToGroup` returns list form (upper-case, no prefix). The `Allelelist_history.txt` reader (TestSpec S10, `NA` cells) is not implemented (5.3).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Six-line `#` header, release number of README "Versioning", `AlleleID,Allele`, three-field group lines with the file's own code, six-field `hla_nom.txt`, `>HLA:id name length bp` FASTA, `md5checksum.txt` lines [1][4]
- hla.dat entry structure, `FT` column rule, `join` / `<` / `>` locations, `/codon_start`, `/pseudo`, `/partial`, multi-line `/translation`, 0 BP stubs [2]
- G/P membership rules (null alleles in G only) and the retention rule [4]
- Field-prefix reduction of WHO names [5][6]
- Affine-gap BLOSUM62 alignment with free end gaps and the 37 positions [7][8][9]

**Intentionally simplified:**

- Pseudosequence: alignment to one A*02:01 precursor instead of the clustal multiple alignment of MHCflurry; **consequence:** for proteins whose alignment ties or is partial the result can differ from the bundled table (`X` where MHCflurry holds a residue, or a residue from another equally scoring alignment).
- `GetCdsSequence` of an entry without CDS is the empty string, `TranslateCds` is null (no exception), so a stream of entries can be mapped without a filter.

**Not implemented:**

- `Allelelist_history.txt` (112 release columns, `NA` cells) and the `rel_dna_ser.txt` serology table; **users should rely on:** the file itself or py-ard.
- Complement-strand CDS locations (rejected with `FormatException`; every IPD-IMGT/HLA entry is forward-strand).
- Download or caching of the release (licence CC BY-ND, [3]); the caller supplies the files.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Suffix policy of the reduction | Assumption | a name shortened to 2 or 3 fields loses N/L/S/C/A/Q | accepted | ASM-02, as py-ard `lgx` |
| 2 | Ties of the alignment | Deviation | on real 3.66.0 proteins the result equals the bundled MHCflurry table for 11 142 of 11 594 alleles (448 differ only where the 2020 table has `X`, 4 at partial edges); the Biopython 1.89 oracle gives 11 141 and 5 because it breaks the tie of A*11:137:01N (partial null allele) the other way | accepted | external test X7b; the table is the reference |
| 3 | Group file duplicates | Assumption | a member in two coded groups of one file is a `FormatException` | accepted | the real 3.66.0 files have none |
| 4 | Lookup by prefixed name | Assumption | ASM-01 | accepted | |
| 5 | The release's own md5 line | Observation | `md5checksum.txt` lists itself with the digest of an empty file, so its self-line cannot verify the downloaded file | noted | external test X8 skips that line |
| 6 | MCP exposure | Open | no MCP tool yet; large files need workspace handles | open | U7 of the batch |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Allelelist without `#` lines | parsed, `release` null | releases before 3.32.0 [1] |
| Extra `# disclaimer:` header line | parsed identically, key kept | files under development [4] |
| `A*;90:03;` | one member, `GroupCode` null | empty code = ungrouped [4] |
| Member list of 5855 characters | no truncation | longest real line [4] |
| Group whose first member left | code of the file (`91:01:01G`), not recomputed | retention rule [4] |
| Null allele | G group yes, P group none; `ReduceToGroup(.., P)` is the allele | [4], ASM-05 |
| `HFE*002`, `MICA*090:01` | one-field / three-digit names accepted, reduction returns the name | [1] |
| `A*90:03X`, `A*90:03G` as allele names | `FormatException` | G and P are group codes [5] |
| Protein FASTA `70 bp` | 70 amino acids, not nucleotides | [1] |
| `ID ... 0 BP.` entry | `IsStub`, empty sequence, no CDS | [2] |
| `join(<1..46,59..>97)`, `/codon_start=2` | partial flags, 85 nt CDS, translation without the first nucleotide and without stop | [2] |
| `/pseudo` entry without `/translation` | `IsPseudo`, `Translation` null | [2] |
| Entry without final `//` | `FormatException`, never returned | ASM-06 |
| Deleted residue at a pseudosequence position, or protein ending early | `X` | [7] |
| Unknown FT key or qualifier | kept, parsing unaffected | README testing branch [1] |
| CRLF files | identical result | ASM-07 |

### 6.2 Limitations

The reader needs the caller to download and cite the release; it cannot check that a file is from a given release other than by `VerifyChecksum` against the release's `md5checksum.txt`. `ParseDat` over the real 353 MB file takes seconds and holds one entry at a time, but `Build` with the genomic FASTA (142 MB of text) holds every sequence. The pseudosequence hook is anchored on A*02:01 and meant for class I proteins; for other chains the positions have no meaning. Results are research-grade, alpha, not for clinical or diagnostic use: HLA typing for transplantation or diagnosis uses validated laboratory systems.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
using var listText = new StreamReader("Allelelist.txt");
var list = HlaAlleleDatabase.ParseAlleleList(listText, out HlaReleaseInfo? release);   // release?.Version == "IPD-IMGT/HLA 3.66.0"
using var g = new StreamReader("hla_nom_g.txt");
using var p = new StreamReader("hla_nom_p.txt");
HlaAlleleDatabase db = HlaAlleleDatabase.Build(
    list,
    HlaAlleleDatabase.ParseGroupFile(g, out _),
    HlaAlleleDatabase.ParseGroupFile(p, out _));

db.GetGGroup("A*02:01:01:01");                    // "A*02:01:01G"
db.GetPGroup("A*01:01:01:02N");                   // null: a null allele has no P group
db.ResolveTyping("A*02:01/02:02", HlaGroupKind.P); // distinct P groups in input order
HlaAlleleDatabase.ReduceResolution("A*01:01:01:02N", 2); // "A*01:01" (suffix dropped, ASM-02)
```

**Numerical walk-through (synthetic fixture).** CDS `join(13..45,142..186,261..296,399..437,518..547,646..675)` has segments of 33 + 45 + 36 + 39 + 30 + 30 = 213 nt = 70 codons + `TAA`, translating to a 70-residue protein. The real HLA00001 location `join(301..373,504..773,1015..1290,1870..2145,2248..2364,2807..2839,2982..3029,3199..3203)` sums to 73 + 270 + 276 + 276 + 117 + 33 + 48 + 5 = 1098 = 366 codons = 365 residues + stop [1][2].

### 7.3 Related Tests, Evidence, or Documents

- Tests: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/HlaAlleleDatabase_*_Tests.cs` (147 fast-tier tests on synthetic fixtures in `TestData/Hla/`; 19 external tests `HlaAlleleDatabase_RealRelease_External_Tests.cs` that need `SEQERON_IMGTHLA_DIR`, category `RequiresExternalData`) cover `INV-01` ... `INV-13`, `ASM-01` ... `ASM-09`
- Evidence: [HLA-DB-001-Evidence.md](../../Evidence/HLA-DB-001-Evidence.md); TestSpec: [HLA-DB-001.md](../../../tests/TestSpecs/HLA-DB-001.md)
- Oracles: `tools/review/oracles/B29/hla_db_fixture_oracle.py` (synthetic fixtures), `tools/review/oracles/B29/hla_db_oracle.py` (py-ard 2.4.6, own parsers, Biopython 1.89 on the real release)
- Related: [HLA_Nomenclature_And_Allele_Specific_LOH.md](HLA_Nomenclature_And_Allele_Specific_LOH.md), [MHCflurry_Model_Directory_Conversion.md](MHCflurry_Model_Directory_Conversion.md), [MHC_Peptide_Binding_Classification.md](MHC_Peptide_Binding_Classification.md)

## 8. References

1. IPD-IMGT/HLA Database, release 3.66.0 files and `README.md`. https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/ ; https://github.com/ANHIG/IMGTHLA
2. IPD-IMGT/HLA `Manual.md` (hla.dat format, based on the EMBL Nucleotide User Manual). https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/Manual.md
3. IPD-IMGT/HLA `LICENCE.md` (Creative Commons Attribution-NoDerivs; citation required). Robinson J, Malik A, Parham P, Bodmer JG, Marsh SGE. IMGT/HLA - a sequence database for the human major histocompatibility complex. Tissue Antigens 2000; 55:280-287. https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/LICENCE.md
4. IPD-IMGT/HLA `wmda/README.md` (`hla_nom.txt`, `hla_nom_g.txt`, `hla_nom_p.txt`, retention rule) and hla.alleles.org "G groups". https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/wmda/README.md ; https://hla.alleles.org/pages/p&g_groups/g_groups/
5. WHO Nomenclature Committee for Factors of the HLA System. Naming Alleles. https://hla.alleles.org/pages/nomenclature/naming_alleles/ ; Marsh SGE et al. Nomenclature for factors of the HLA system, 2010. Tissue Antigens 75(4):291-455. https://doi.org/10.1111/j.1399-0039.2010.01466.x
6. py-ard 2.4.6 (NMDP). https://pypi.org/project/py-ard/
7. O'Donnell TJ, Rubinsteyn A, Laserson U. MHCflurry 2.0: Improved Pan-Allele Prediction of MHC Class I-Presented Peptides by Incorporating Antigen Processing. Cell Systems 2020; 11(1):42-48.e7. https://doi.org/10.1016/j.cels.2020.06.010 ; source `mhcflurry/mhcseqs_pseudosequences.py`, `downloads-generation/allele_sequences/` (Apache-2.0). https://github.com/openvax/mhcflurry
8. Nielsen M et al. NetMHCpan, a method for quantitative predictions of peptide binding to any HLA-A and -B locus protein of known sequence. PLoS ONE 2007; 2(8):e796. https://doi.org/10.1371/journal.pone.0000796
9. HLA-DB-001 Evidence, section "Pseudosequence finding" (37 positions, 11 141 / 11 594 exact with Biopython 1.89 `PairwiseAligner`). [HLA-DB-001-Evidence.md](../../Evidence/HLA-DB-001-Evidence.md)
