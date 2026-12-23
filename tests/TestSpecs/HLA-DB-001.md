# Test Specification: HLA-DB-001

**Test Unit ID:** HLA-DB-001
**Area:** Oncology
**Algorithm:** IPD-IMGT/HLA allele-database reader (`hla.dat` EMBL, `Allelelist.txt`, `hla_nom.txt`, `hla_nom_g.txt` / `hla_nom_p.txt`, FASTA, release header, `md5checksum.txt`), WHO resolution reduction, G/P group lookup, MHC pseudosequence derivation hook
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use. Evidence: `docs/Evidence/HLA-DB-001-Evidence.md` (source of truth). No C# exists yet (phase U3, batch B29).

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

Evidence ids used in the tables below (every row cites one; points are those of the Evidence file):

| Id | Source | Authority Rank | URL | Accessed |
|----|--------|---------------|-----|----------|
| IMGT-n | IPD-IMGT/HLA release 3.66.0 files + README / Manual / wmda README / LICENCE, "Key Extracted Points" n = 1..11 of the Evidence | 1 (database), 2 (format docs) | https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/ ; https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/ | 2026-12-23 |
| WHO-n | hla.alleles.org "Naming Alleles", points n = 1..4 | 2 | https://hla.alleles.org/pages/nomenclature/naming_alleles/ | 2026-12-23 |
| WHO-G | hla.alleles.org "G groups" | 2 | https://hla.alleles.org/pages/p&g_groups/g_groups/ | 2026-12-23 |
| MHCF-n | MHCflurry source (openvax/mhcflurry, Apache-2.0), points n = 1..3 | 3 | https://github.com/openvax/mhcflurry | 2026-12-23 |
| NIE-1 | Nielsen et al. 2007 PLoS ONE 2(8):e796 (34-residue pseudosequence) | 1 | https://doi.org/10.1371/journal.pone.0000796 | 2026-12-23 |
| PYARD-n | py-ard 2.4.6 reference implementation, points n = 1..3 | 3 | https://pypi.org/project/py-ard/ | 2026-12-23 |
| PSEUDO | Evidence section "Pseudosequence finding" (37 positions, derivation, 11 141 / 11 594 exact) | 3 (own derivation vs MHCflurry table) | `tools/review/oracles/B29/hla_db_oracle.py` | 2026-12-23 |
| CORNER-n | Evidence "Documented Corner Cases", items n = 1..14 | 1-2 | as IMGT | 2026-12-23 |
| FIXT | Hand-specified SYNTHETIC fixtures `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Hla/*` and their independent Python generator/oracle `tools/review/oracles/B29/hla_db_fixture_oracle.py`; hand computations in Appendix A of this file | derived from the format facts IMGT-3..9 and the standard genetic code | - | 2026-12-23 |
| GC-1 | NCBI standard genetic code (translation table 1), used through the repo's `Translator` and re-implemented in the oracle script | 1 | https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi (not re-opened here; the table is stated in the oracle script and cross-checked with Biopython 1.89 `Seq.translate`) | 2026-12-23 |

### 1.2 Key Evidence Points

1. Release identity: `release_version.txt` is a six-line `#` file (`# file/date/version/origin/repository/author`), no final newline; version `IPD-IMGT/HLA 3.66.0`, date `2026-10-14`; release number = nomenclature.quarter.sequence (3.44.0 = 3440, "Latest" 3.66.0 = 3660) — IMGT-1, PYARD-1.
2. All list files (`Allelelist.txt`, `Allelelist_history.txt`, `hla_nom*.txt`) have exactly six `#` header lines; older files (< 3.32.0) have none; `Allelelist.txt` is `AlleleID,Allele` csv without `HLA-` prefix — IMGT-2, IMGT-4, CORNER-12.
3. Allele names `GENE*F1[:F2[:F3[:F4]]][suffix]`, suffix in N/L/S/C/A/Q; 47 424 names all parse; MICA/MICB/HFE have three-digit first fields and 312 one-field names; long fields (`A*01:1040`, `C*02:254N`) — IMGT-4, WHO-1..4, CORNER-6..8.
4. Group files are `GENE*;members;code` (3 `;` fields); members slash-separated in 2/3/4-field name form with optional suffix; empty code = ungrouped; N alleles are members of G groups and never of P groups (and are absent from `hla_nom_p.txt`); the group code is read from the file, never recomputed (retained-name rule) — IMGT-7, WHO-G, PYARD-3, CORNER-3..5.
5. `hla_nom.txt` has six `;` fields (locus, name, assigned, deleted, identical/renamed-to, reason); allele rows have locus `X*`, antigen rows a bare locus — IMGT-6.
6. FASTA header `>HLA:<id> <name> <len> bp`, 60 columns, the protein file also labels its amino-acid length `bp` — IMGT-8, CORNER-10.
7. `hla.dat`: EMBL entries, `FT` key at column 6, text at column 22 (file reality, not the Manual's column 26); CDS = `join(...)` over several `FT` lines with `<`/`>` partial markers; multi-line `/translation`; `/pseudo`, `/partial`, `/codon_start`; stubs `ID ...; 0 BP.` without CDS; MICA/MICB/TAP/HFE names carry no `HLA-` — IMGT-9, CORNER-1, CORNER-2, CORNER-11.
8. Real A*01:01:01:01 entry: `join(301..373,504..773,1015..1290,1870..2145,2248..2364,2807..2839,2982..3029,3199..3203)` over 2 FT lines; the eight exons sum to 73+270+276+276+117+33+48+5 = **1098** nt = `hla_nuc` length = 366 codons (365 aa + stop) — IMGT-8, IMGT-9 (arithmetic checked in Appendix A).
9. Licence CC BY-ND: no excerpts or derived tables of the real files are committed; fixtures are synthetic; only single quoted names / group codes with citation appear as expectations — IMGT-10, CORNER-14.
10. Pseudosequence: the bundled 37-residue table = residues at mature A*02:01 positions `7, 9, 24, 45, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84, 91, 95, 97, 99, 102, 114, 116, 118, 143, 147, 150, 152, 156, 158, 159, 163, 167, 171, 199` (A*02:01 signal peptide 24 aa); gaps are `X`; positions are alignment columns, so the hook must align, not index — PSEUDO, MHCF-2, NIE-1.
11. md5: `md5checksum.txt` lines `MD5 (<name>) = <32 hex>` — IMGT-1/Evidence M14 (`MD5 (Allelelist.txt) = a12bfb4eba8525ce89884c5bb944c178`).

### 1.3 Documented Corner Cases

CORNER-1 gene prefix (`HLA-` only in hla.dat DE and `/allele`, except MICA/MICB/TAP1/TAP2/HFE); CORNER-2 deleted-allele stubs; CORNER-3 ungrouped alleles (empty code) and mixed 2/3/4-field members; CORNER-4 N alleles in G, not in P; CORNER-5 group name retained after the first member leaves; CORNER-6 suffix on reduced names (policy A2); CORNER-7 three-digit and one-field names; CORNER-8 long fields; CORNER-9 `NA` cells in Allelelist_history; CORNER-10 `bp` label on protein FASTA; CORNER-11 partial CDS, `/pseudo`, missing `/translation`; CORNER-12 optional/extra header lines, no final newline; CORNER-13 lines up to 5855 characters; CORNER-14 licence.

### 1.4 Known Failure Modes / Pitfalls

1. Recomputing a G group name from its first listed member (py-ard) is wrong when the first member left the group: `C*02:254N` file → `C*02:10:01G`, py-ard → `C*02:02:37G` — PYARD-3, IMGT-7.
2. Indexing the protein at fixed positions without alignment gives wrong residues after indels and cannot produce `X` — PSEUDO.
3. Treating the FASTA `bp` label of the protein file as a nucleotide count — CORNER-10.
4. Treating a stub (`0 BP`, no CDS) as a sequence-bearing entry, or treating its free-text DE (`2011)`) as a description — CORNER-2.
5. Dropping the null allele from G groups or placing it in a P group — CORNER-4.
6. Reading the `FT` text at the Manual's column 26 instead of column 22 — IMGT-9.
7. Silent acceptance of truncated input (no `//`, short FT lines) — format contract (ASSUMPTION A6 pins the error type).

---

## 2. Canonical Methods Under Test

New file `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/HlaAlleleDatabase.cs`, namespace `Seqeron.Genomics.Oncology`, additive; test classes live in `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/`. The reader takes caller-supplied files only (no download, no bundled data, CORNER-14). Existing `OncologyAnalyzer.ParseHlaAllele` / `HlaAllele` / `HlaExpressionSuffix` (ONCO-HLA-001, B25) are reused (DUP check: `docs/Validation/review-2026-09/DUP_MAP.md` has no HLA-database entry; `EmblParser.ReadRecords`, `FastaParser`, `Translator.Translate` already exist and are to be reused by U5 if a project reference Oncology → IO is acceptable, otherwise a minimal line reader inside the new file; see Open Question 1).

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `static HlaReleaseInfo ParseReleaseHeader(TextReader reader)` (+ `Stream`/`string path` overloads) | HlaAlleleDatabase | Canonical | `#` header of `release_version.txt` and of every list file: keys `file,date,version,origin,repository,author` (+ unknown keys tolerated); `Version`, `ReleaseNumber = major*1000+minor*10+patch`, `Date` |
| `static IReadOnlyList<HlaAlleleListEntry> ParseAlleleList(TextReader reader, out HlaReleaseInfo? release)` | HlaAlleleDatabase | Canonical | `AlleleID,Allele` csv; entry = `(AlleleId, Name, HlaAllele Allele)`; name parsed by the existing `OncologyAnalyzer` parser (list names have no `HLA-`; try as-is, then with `HLA-` prepended — ASSUMPTION A4) |
| `static IReadOnlyList<HlaGroupLine> ParseGroupFile(TextReader reader, out HlaReleaseInfo? release)` | HlaAlleleDatabase | Canonical | `hla_nom_g.txt` / `hla_nom_p.txt`; `HlaGroupLine(Gene, Members, GroupCode?)`; `Gene` without `*` |
| `static IReadOnlyList<HlaNomenclatureLine> ParseNomenclature(TextReader reader, out HlaReleaseInfo? release)` | HlaAlleleDatabase | Canonical | six `;` fields; `Locus`, `Name`, `DateAssigned`, `DateDeleted?`, `IdenticalOrRenamedTo?`, `Reason?`, `IsAlleleRow` (locus ends with `*`) |
| `static IEnumerable<HlaSequenceRecord> ParseFasta(TextReader reader)` | HlaAlleleDatabase | Canonical | `HlaSequenceRecord(AlleleId, Name, DeclaredLength, Sequence)`; upper-case; multi-line concatenated |
| `static IEnumerable<HlaDatEntry> ParseDat(TextReader reader)` | HlaAlleleDatabase | Canonical | lazy; `HlaDatEntry(AlleleId, SequenceVersion, DeclaredLength, Description, AlleleQualifier?, IsStub, Cds?, Translation?, Sequence, Features)`; `HlaCds(Segments, IsPartial5, IsPartial3, CodonStart, IsPseudo)` |
| `static string GetCdsSequence(HlaDatEntry entry)` / `static string? TranslateCds(HlaDatEntry entry)` | HlaAlleleDatabase | Canonical | join of the `CDS` segments over `Sequence` (upper-case), then `codon_start` offset and standard-code translation to the first stop through `Translator`; null for stubs |
| `static string ReduceResolution(string alleleName, int fields)` and `static HlaAllele ReduceResolution(HlaAllele allele, int fields)` | HlaAlleleDatabase | Canonical | 2..4 fields; suffix policy A2; prefix style of the input preserved |
| `static HlaAlleleDatabase Build(IEnumerable<HlaAlleleListEntry> list, IEnumerable<HlaGroupLine> gGroups, IEnumerable<HlaGroupLine> pGroups, IEnumerable<HlaSequenceRecord>? protein = null, IEnumerable<HlaSequenceRecord>? cds = null, IEnumerable<HlaSequenceRecord>? genomic = null, IEnumerable<HlaDatEntry>? dat = null)` | HlaAlleleDatabase | Canonical | cross-file assembly; `FormatException` on duplicate AlleleID or duplicate name |
| `bool TryGetAllele(string nameOrId, out HlaAlleleRecord record)`; `HlaAlleleRecord? Find(...)` | HlaAlleleDatabase | Canonical | lookup by AlleleID or by name; trimming, case-insensitive gene, optional `HLA-` prefix (ASSUMPTION A1); exact full-name match only (a 2-field truncation of a 4-field name is not an allele) |
| `string? GetGGroup(string name)`, `string? GetPGroup(string name)` | HlaAlleleDatabase | Canonical | code as `GENE*code` (list form) read from the file; null when ungrouped / not in file |
| `IReadOnlyList<string> GetGroupMembers(string groupCode)` | HlaAlleleDatabase | Canonical | members as full list names in file order; empty if unknown code |
| `string ReduceToGroup(string name, HlaGroupKind kind)` and `IReadOnlyList<string> ResolveTyping(string typing, HlaGroupKind kind)` | HlaAlleleDatabase | Canonical | grouped → code; ungrouped (including an N allele for P) → the allele name itself (py-ard behaviour, ASSUMPTION A5); typing `A*90:01:01:01/90:02:01:01` → distinct codes in input order |
| `static IReadOnlyList<int> PseudosequencePositions37` | HlaAlleleDatabase | Canonical | the 37 mature A*02:01 positions (PSEUDO) |
| `static string DerivePseudosequence(string protein, string referenceProtein, int referenceSignalLength = 24, IReadOnlyList<int>? positions = null)` | HlaAlleleDatabase | Canonical | global BLOSUM62 affine alignment (open -10, extend -1, free end gaps) of `protein` to `referenceProtein`; residue at each mature reference position, `X` if gap/uncovered; A*02:01-anchored (ASSUMPTION A3) |
| `static IReadOnlyDictionary<string,string> ParseChecksumFile(TextReader reader)`; `static bool VerifyChecksum(string fileName, Stream content, IReadOnlyDictionary<string,string> checksums)` | HlaAlleleDatabase | Canonical | `MD5 (name) = hash`; false when the name is unlisted or the digest differs |
| `OncologyAnalyzer.ParseHlaAllele` / `TryParseHlaAllele` / `HlaAllele` | OncologyAnalyzer | Delegate | reused; 1-2 smoke tests (list-form names, long fields); deep tests stay in ONCO-HLA-001 |
| `Translator.Translate` | Translator | Delegate | consistency of `/translation` with the standard code (M35) |

Input conventions (all parsers): LF and CRLF accepted (S5); extra `#` header lines and unknown FT keys/qualifiers tolerated (S6); null reader → `ArgumentNullException`; malformed content → `FormatException` whose message contains the 1-based line number (ASSUMPTION A6).

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `ReleaseNumber = 1000*major + 10*minor + patch` of `Version` (3.44.0 → 3440, 3.66.0 → 3660) | Yes | IMGT-1 (README Versioning), PYARD-1 |
| INV-2 | A parsed allele's `Name` round-trips: `Gene*Fields joined by ':'` + suffix letter equals the Allelelist text | Yes | IMGT-4 |
| INV-3 | `ReduceResolution(n, k)` has min(k, fieldCount) fields and its fields are a prefix of the allele's fields; reduction is idempotent and `Reduce(Reduce(n,3),2) = Reduce(n,2)` | Yes | WHO-1..3 |
| INV-4 | A suffix is retained iff the reduction does not shorten the name (policy A2) | **ASSUMPTION A2** | CORNER-6, PYARD-2 |
| INV-5 | Every G/P code returned by a lookup is the literal third field of a file line whose member list contains the allele | Yes | IMGT-7 |
| INV-6 | An N-suffixed allele has a G group when listed in a G line and never a P group | Yes | IMGT-7, CORNER-4 |
| INV-7 | `GetGroupMembers(code)` contains exactly the alleles whose `GetXGroup` equals `code` (both directions agree) | Yes | IMGT-7 |
| INV-8 | Number of FASTA `hla_prot` records = number of `hla.dat` entries having a `/translation`; and for every such entry `Translate(GetCdsSequence(entry)) == Translation == FASTA protein` | Yes | IMGT-8, IMGT-9 (Evidence: 47 176 = 47 176), GC-1 |
| INV-9 | `GetCdsSequence` of a live entry equals the `hla_nuc` record of the same AlleleID; its length is a multiple of 3 for a complete CDS | Yes | IMGT-8 (1098 = 366 x 3) |
| INV-10 | `IsStub ⇔ DeclaredLength == 0 ⇔ no CDS`; stubs are never in `Allelelist` | Yes | CORNER-2 |
| INV-11 | `DerivePseudosequence(ref, ref)` has 37 characters, none `X`, and equals the reference residues at the 37 positions; output length is always the number of positions | Yes | PSEUDO |
| INV-12 | Parsing LF text and the same text with CRLF gives equal results | **ASSUMPTION A7** (sources specify LF only) | IMGT-3 |
| INV-13 | No parser reads a file path, the network or the clock (caller-supplied readers only) | Yes (by construction / architecture test) | CORNER-14 |

---

## 4. Test Cases

Fixture directory `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Hla/` (all SYNTHETIC, IDs `HLA99xxx`, alleles `A*90..`, `B*91..`, `MICA*090:01`, `HFE*902`, pseudo-alleles `A*92..`; release `IPD-IMGT/HLA 3.99.0`, date `2099-01-01`): `release_version.txt` (no final newline), `Allelelist.txt` (14 rows), `hla_nom_g.txt`, `hla_nom_p.txt`, `hla_nom.txt`, `hla_prot.fasta`, `hla_nuc.fasta`, `hla_gen.fasta`, `hla.dat` (7 entries), `hla_prot_pseudo.fasta`, `md5checksum.txt`, plus `.gitattributes` (`* -text`) and `README.SYNTHETIC.txt`. Hand computations: Appendix A. "Inline" = the test supplies a hand-written string. "[real]" = a single allele name / group code / line quoted from IPD-IMGT/HLA 3.66.0 as cited (fact, not a copy of a file). CRLF variants are produced in the test by `Replace("\n", "\r\n")`.

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Release header, no final newline | `ParseReleaseHeader(release_version.txt)` | `Version = "IPD-IMGT/HLA 3.99.0"`, `ReleaseNumber = 3990`, `Date = 2099-01-01`, header keys `file,date,version,origin,repository,author` (6) | IMGT-1, INV-1, FIXT |
| M2 | Release number mapping [real] | inline `# version: IPD-IMGT/HLA 3.66.0` and `... 3.44.0` | 3660 and 3440 | IMGT-1 (README "3.44.0 2021-04-20"), PYARD-1 (log `Version: 3660`) |
| M3 | List-file header | `ParseAlleleList(Allelelist.txt, out release)` | six `#` lines read into `release` (version 3.99.0), data starts after `AlleleID,Allele`; entry count 14 | IMGT-2, IMGT-4 |
| M4 | Allelelist rows | first row `HLA99001,A*90:01:01:01`; second `HLA99002,A*90:01:01:02N` | row 1: Id `HLA99001`, Gene `A`, Fields `90,01,01,01`, Suffix None; row 2: Suffix Null; the `AlleleID,Allele` header row is not an entry; counts: suffix N 1, L 1, Q 1, none 11 | IMGT-4, INV-2, FIXT |
| M5 | Expression suffix letters [real] | inline names `A*01:01:01:02N`, `A*24:02:01:02L`, `A*01:248Q`, `A*01:01:38L` | suffix Null, Low, Questionable, Low; fields of the first `01,01,01,02` | IMGT-4, IMGT-7 (members `01:01:01:02N`, `01:01:38L`, `01:248Q`), WHO-4 |
| M6 | Suffixes S, C, A and invalid letters | inline `A*90:10S`, `A*90:11C`, `A*90:12A`; `A*90:03X`, `A*90:03G` | Secreted, Cytoplasm, Aberrant; the last two throw `FormatException` (G/P are group codes, not allele suffixes) | WHO-4 (S defined; C, A via ONCO-HLA-001 Evidence), ONCO-HLA-001 parser contract |
| M7 | Names in list form and unusual shapes [real] | inline `HFE*002`, `MICA*008`, `A*01:1040`, `C*02:254N`, `A*02:1040:01`, `DRB1*15:01:01:01` | all accepted without `HLA-`; `HFE*002` fields `002`; `A*01:1040` fields `01,1040`; `C*02:254N` suffix Null, fields `02,254`; field counts 1,1,2,2,3,4 | CORNER-7, CORNER-8, IMGT-4 |
| M8 | Reduction to 3 and 2 fields | `A*90:01:01:01` → 3 / 2; real `A*02:01:01:01` → 3 / 2 | `A*90:01:01`, `A*90:01`; `A*02:01:01`, `A*02:01` | WHO-1..3, PYARD-2 (`exon` `A*02:01:01`, `lgx` `A*02:01`) |
| M9 | Reduction keeps short names | `A*90:03` → 2, 3, 4; `A*90:01:02` → 2, 3, 4; `HFE*902` → 2; `MICA*090:01` → 2; real `HFE*002` → 2 | `A*90:03`; `A*90:01:02` stays at 3 and 4 (`A*90:01:02`), `A*90:01` at 2; `HFE*902`; `MICA*090:01`; `HFE*002` | CORNER-7 ("two-field reduction of a one-field name is the name itself") |
| M10 | Suffix policy when truncating (A2) | `A*90:01:01:02N` → 2, 3, 4; `A*90:02:01:02L` → 2; `B*91:02:01Q` → 2, 3; real `A*01:01:01:02N` → 2; real `A*24:02:01:02L` → 2 | `A*90:01`, `A*90:01:01`, `A*90:01:01:02N` (not shortened: suffix kept); `A*90:02`; `B*91:02`, `B*91:02:01Q`; `A*01:01`; `A*24:02` | CORNER-6, PYARD-2 (lgx drops suffix), ASSUMPTION A2 |
| M11 | Reduction preserves prefix style | `ReduceResolution("HLA-A*90:01:01:01", 2)` and the `HlaAllele` overload | `HLA-A*90:01`; `HlaAllele.Name = "HLA-A*90:01"`, Fields `90,01` | ONCO-HLA-001 `HlaAllele.Name` contract, ASSUMPTION A1 |
| M12 | Reduction argument contract | `fields` = 1, 5, 0, -1; null/empty name; unparsable name | `ArgumentOutOfRangeException` (fields), `ArgumentNullException`, `ArgumentException` (blank), `FormatException` | WHO-3 (min two fields, max four), ONCO-HLA-001 contract |
| M13 | G group file format | `ParseGroupFile(hla_nom_g.txt)` | 10 lines; line 1 `Gene A`, members `90:01:01:01, 90:01:01:02N, 90:01:02` (mixed 4/4+N/3-field), `GroupCode 90:01:01G`; line 8 members `91:02:01Q, 91:03:01`, code `91:01:01G`; header 6 `#` lines read | IMGT-7, CORNER-3, FIXT |
| M14 | Empty code = ungrouped | line `A*;90:03;` | `GroupCode = null`, one member `90:03` | IMGT-7 ("code field is EMPTY"), CORNER-3 |
| M15 | Real group lines [real] | inline `A*;01:23:01/01:23:02;01:23P` and `A*;01:01:02;` | members `01:23:01, 01:23:02`, code `01:23P`; second: member `01:01:02`, code null | IMGT-7 (real lines) |
| M16 | Very long line | inline line of 5855 characters (members `90:01:01:01`-style, generated `90:NN:NN:NN`, count asserted) | parsed, member count equals the generated count, no truncation | IMGT-3, CORNER-13 |
| M17 | Group file malformed | inline lines with 2 fields, 4 fields, and an empty member list (`A*;;90:01P`) | `FormatException` each, message contains the line number (header lines counted) | ASSUMPTION A6, IMGT-7 (3 fields) |
| M18 | G group lookup | `GetGGroup` on built fixture DB: `A*90:01:01:01`; `A*90:01:01:02N`; `A*90:01:02`; `A*90:02:01:02L`; `A*90:03`; `MICA*090:01` | `A*90:01:01G`; `A*90:01:01G` (N is a G member); `A*90:01:01G` (3-field member of the same group); `A*90:02:01G`; `null`; `null` | IMGT-7, CORNER-3, CORNER-4, INV-5, INV-6 |
| M19 | P group lookup | `GetPGroup`: `A*90:01:01:01`; `A*90:01:02`; `A*90:02:01:02L`; `B*91:03:01`; `A*90:01:01:02N`; `A*90:03` | `A*90:01P`; `A*90:01P`; `A*90:02P`; `B*91:01P`; `null` (N has no P group, absent from the P file); `null` | IMGT-7, CORNER-4, INV-6 |
| M20 | Group code from file, not recomputed | `GetGGroup("B*91:02:01Q")`, `GetGGroup("B*91:03:01")`, `GetPGroup("B*91:02:01Q")`, `GetPGroup("B*91:01:01:01")` | `B*91:01:01G`, `B*91:01:01G` (the group keeps the name of a member that left; first listed member would give `B*91:02:01G`), `null`, `B*91:01P` | IMGT-7 retention rule (README verbatim), PYARD-3, CORNER-5 |
| M21 | Group membership both directions | `GetGroupMembers("A*90:01:01G")`, `GetGroupMembers("A*90:01P")`, `GetGroupMembers("A*99:99:99G")` | `[A*90:01:01:01, A*90:01:01:02N, A*90:01:02]`; `[A*90:01:01:01, A*90:01:02]` (file order, N excluded); empty; every member's `GetGGroup` equals the code | INV-7, IMGT-7 |
| M22 | Reduce-to-group policy | `ReduceToGroup(name, G/P)` for `A*90:01:01:01`, `A*90:01:01:02N`, `A*90:03`, `B*91:02:01Q` | G: `A*90:01:01G`, `A*90:01:01G`, `A*90:03`, `B*91:01:01G`; P: `A*90:01P`, `A*90:01:01:02N`, `A*90:03`, `B*91:02:01Q` (ungrouped → the allele itself) | PYARD-2 ("an allele that belongs to no group is returned unchanged"; P of the N allele is the allele itself), ASSUMPTION A5 |
| M23 | Lookup by name, id, prefix, case (A1) | `TryGetAllele` with `A*90:01:01:01`, `HLA-A*90:01:01:01`, `hla-a*90:01:01:01`, ` A*90:01:01:01 `, `HLA99001`, `MICA*090:01`, `HLA-MICA*090:01` | all return record `HLA99001` (resp. `HLA99009` for MICA); `Allele.Gene = "A"`; record `GGroup = A*90:01:01G`, `PGroup = A*90:01P` | ASSUMPTION A1, IMGT-4, CORNER-1 |
| M24 | Lookup misses | `A*90:01` (truncation, not a full name), `A*99:99`, `HLA99999`, `""`, null | `false` (empty/null → `ArgumentException` / `ArgumentNullException`) | IMGT-7 (members are full names), INV-5 |
| M25 | hla_nom.txt rows | `ParseNomenclature(hla_nom.txt)` | 5 lines; line 3 `A*; 90:01:01:02N; 2005-04-29`, not deleted; line 4 `A*; 9005N; assigned 1999-02-16; deleted 2001-07-17; IdenticalOrRenamedTo 90:01:01:02N; Reason "Sequence identical"`; `IsAlleleRow` true | IMGT-6 (real line `A*;0105N;19990216;20010717;01:04:01:01N;Sequence identical`) |
| M26 | Antigen rows | line 1 `A;90;19680101;;;`, line 5 `Cw;11;19871121;19911114;1;Sequence error` | `IsAlleleRow` false for both; line 1 no deletion date, `IdenticalOrRenamedTo` null; line 5 deleted 1991-11-14, renamed-to `1`, reason `Sequence error` | IMGT-6 (real lines `A;1;19680101;;;`, `Cw;11;...`) |
| M27 | Nomenclature malformed | inline line with 5 and with 7 `;`-fields, bad date `2005-04-29` in field 3 | `FormatException` each with line number | IMGT-6 (exactly six fields), ASSUMPTION A6 |
| M28 | FASTA records | `ParseFasta(hla_prot.fasta)` | 4 records; first `AlleleId HLA99001`, `Name A*90:01:01:01`, `DeclaredLength 70`, sequence = the 70-aa string of Appendix A (two lines of 60 + 10 joined); `Sequence.Length == DeclaredLength` for all four | IMGT-8, FIXT |
| M29 | FASTA label is not a nucleotide count | protein record `HLA99001` (70 aa, label `70 bp`) and null allele `HLA99002` | protein returned as given; `HLA99002` sequence = 19 aa `MKTAYIAKQRQISFVKSHF` (truncated null-allele protein, not padded, not rejected) | CORNER-10, IMGT-8, CORNER-4 |
| M30 | FASTA nuc/gen counts and lengths | `hla_nuc.fasta`, `hla_gen.fasta` | nuc: 3 records of 213, 213, 63; gen: 4 records of 685, 685, 93, 120; 60-column wrapping reassembled (213 = 60+60+60+33) | IMGT-8, FIXT |
| M31 | FASTA malformed | sequence line before any header; header with 3 tokens; empty file | `FormatException` with line number; empty file yields zero records | ASSUMPTION A6, IMGT-8 |
| M32 | hla.dat entry inventory | `ParseDat(hla.dat)` | 7 entries in file order `HLA99001, HLA99002, HLA99011, HLA99012, HLA99009, HLA99900, HLA99901`; stubs `HLA99900`, `HLA99901` (`IsStub`, `DeclaredLength 0`, empty `Sequence`, `Cds` null, `TranslateCds` null); 5 live | IMGT-9, CORNER-2, INV-10 |
| M33 | Stub descriptions | `HLA99900` DE two lines; `HLA99901` DE `2011)` | description of `HLA99900` contains `Sequence shown to be identical to A*90:01:01:02N (July 2001)`; `HLA99901` description `2011)` | IMGT-9 (stub DE forms incl. `2011)`) |
| M34 | Entry header and SQ | entry `HLA99001` | `SequenceVersion 2`, `DeclaredLength 685`, `Sequence.Length 685`, base counts A 185 / C 156 / G 155 / T 189 / other 0 (equal to the SQ header), upper-cased; DE `HLA-A*90:01:01:01, Human MHC Class I sequence`; `AlleleQualifier HLA-A*90:01:01:01`; entry `HLA99002` counts A 187 / C 155 / G 155 / T 188 | IMGT-9, FIXT (Appendix A), ASSUMPTION A8 (case) |
| M35 | CDS join from feature locations | `HLA99001`: `join(13..45,142..186,261..296,399..437,518..547,646..675)` | 6 segments, segment lengths 33,45,36,39,30,30 (sum 213); `GetCdsSequence` = the 213-nt string of Appendix A, starts `ATGAAAACT`, ends `GATCCTTAA`, equals the `hla_nuc` record `HLA99001` | IMGT-9, IMGT-8, INV-9, FIXT |
| M36 | Real location over two FT lines [real] | inline minimal entry with the real `FT   CDS             join(301..373,504..773,1015..1290,1870..2145,2248..2364,` / `FT                   2807..2839,2982..3029,3199..3203)` and a synthetic 3203-nt sequence | 8 segments; segment lengths 73,270,276,276,117,33,48,5; sum 1098 (= `hla_nuc` length 1098 = 366 codons); first segment `301..373`, last `3199..3203` | IMGT-9 (verbatim lines), IMGT-8 (1098 bp) |
| M37 | Multi-line `/translation` and genetic code | `TranslateCds(HLA99001)` vs the entry's `/translation` (two FT lines: 45 + 25 aa) vs `hla_prot` record | all three equal `MKTAYIAKQRQISFVKSHFSRQLEEDLGLIEGPAGWHNPDCVTTMSRYLDGIPQLKGAWYRVNEHFSTDP` (70 aa; stop codon `TAA` not in the protein) | INV-8, GC-1, IMGT-9 |
| M38 | Null allele CDS | `HLA99002` | CDS differs from `HLA99001` only at CDS nt 58-60 (`TAA` replacing `TCT` (Ser)); `TranslateCds` = `MKTAYIAKQRQISFVKSHF` (19 aa) = `/translation` = `hla_prot` record | IMGT-8 (null protein truncated, real `A*01:01:01:02N` = 200 aa), CORNER-4, GC-1 |
| M39 | Partial CDS and codon_start | `HLA99011`: `join(<1..46,59..>97)`, `/codon_start=2`, `/partial` | `IsPartial5` and `IsPartial3` true; segments `1..46`, `59..97`; `GetCdsSequence` 85 nt; `TranslateCds` (codon_start 2: drop 1 nt) = `GSHSMRYFVTSVSRPGRGEPRFIAVGYV` (28 aa, no stop); a complete CDS (`HLA99001`) has both flags false | CORNER-11, IMGT-9 (`join(<1..270,271..546)`, `/codon_start=3` real example) |
| M40 | `/pseudo` entry | `HLA99012`: `join(1..60,80..120)`, `/pseudo`, no `/translation` | `IsPseudo` true, `Translation` null, `GetCdsSequence` length 101, `DeclaredLength 120`; `HLA99001` `IsPseudo` false | CORNER-11, IMGT-9 (1224 `/pseudo`, translation missing for 248) |
| M41 | MICA-style entry (no `HLA-`) | `HLA99009` | DE `MICA*090:01, Human MHC Class I chain-related gene`; `AlleleQualifier MICA*090:01`; segments `8..37`, `52..84`; CDS 63 nt; translation `MRLLPALLCLVLGTAAQVSA` (20 aa) | CORNER-1, IMGT-9 (DE forms), GC-1 |
| M42 | Features, qualifiers, tolerance | `HLA99001` features | keys in order `source, UTR, UTR, CDS, misc_feature, exon x6, intron x5`; exon `/number` 1..6 at `13..45 ... 646..675`, introns 1..5 at `46..141, 187..260, 297..398, 438..517, 548..645`; repeated qualifier `/cell_line` keeps both values `SYN-1`, `SYN-2`; the unknown key `misc_feature` does not break parsing | IMGT-9, IMGT-11, FIXT |
| M43 | Cross-file consistency (INV-8) | all live entries with a `/translation` vs `hla_prot.fasta` | 4 translations (`HLA99001`, `HLA99002`, `HLA99011`, `HLA99009`) = 4 FASTA records, equal by AlleleID; `HLA99012` has neither | INV-8, IMGT-8, IMGT-9 (47 176 = 47 176) |
| M44 | hla.dat malformed | inline: entry without final `//`; `FT   CDS             join(1..x)`; `ID` line without `; SV` | `FormatException` with line number (truncated entry is never returned silently) | ASSUMPTION A6, IMGT-9 |
| M45 | Database assembly | `Build(...)` from all fixture files; record `HLA99001` | `Protein` 70 aa, `Cds` 213 nt, `Genomic` 685 nt, `GGroup A*90:01:01G`, `PGroup A*90:01P`, `IsPartial` false; record `HLA99011`: `IsPartial` true, `Cds` null (no nuc record), `Protein` 28 aa from dat translation; record `HLA99006` (`A*90:03`): all sequences null, groups null | IMGT-4, IMGT-8, IMGT-9, FIXT |
| M46 | Build integrity | duplicate AlleleID; duplicate name; dat stub ids | duplicates throw `FormatException`; stubs `HLA99900`, `HLA99901` are reported (not in `Allelelist`) and produce no record; 14 records | IMGT-9 (stubs absent from Allelelist), CORNER-2, ASSUMPTION A6 |
| M47 | Pseudosequence positions | `PseudosequencePositions37` | exactly the 37 numbers `7, 9, 24, 45, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84, 91, 95, 97, 99, 102, 114, 116, 118, 143, 147, 150, 152, 156, 158, 159, 163, 167, 171, 199`, ascending; removing 91, 102 and 199 leaves the 34 positions of the MHCflurry docstring (its 39-aa list minus 16, 19, 21, 47, 91) | PSEUDO, MHCF-1 (34 = 39 minus 16,19,21,47,91), NIE-1 |
| M48 | Pseudosequence: reference and point substitutions | `hla_prot_pseudo.fasta` `HLA99101` (reference, 270 aa, signal 24) and `HLA99102` | `HLA99101` → `MCLEDVMEGVWSWKASPPNCCLQFDKVHGSQKDTDWT`; `HLA99102` → `WCLWDVMEGVWSWKASPPNCCLWFDKVHGSQKDTDYW` (5 substituted position residues; the 6th substitution at mature 30 is not a position and changes nothing) | PSEUDO, INV-11, FIXT (construction + Biopython BLOSUM62 cross-check) |
| M49 | Pseudosequence: indels shift the mapping | `HLA99103` (residue 36 deleted), `HLA99106` (2 residues inserted after mature 100) | both → `MCLEDVMEGVWSWKASPPNCCLQFDKVHGSQKDTDWT` (identical to the reference: positions are tracked through the alignment, not by index) | PSEUDO ("must align, not index blindly"), MHCF-2 |
| M50 | Pseudosequence: gap and truncation give `X` | `HLA99104` (residue of position 59 deleted), `HLA99105` (ends at mature 150) | `HLA99104` → `MCLEXVMEGVWSWKASPPNCCLQFDKVHGSQKDTDWT`; `HLA99105` → `MCLEDVMEGVWSWKASPPNCCLQFDKVHGXXXXXXXX` (29 residues + 8 `X`) | PSEUDO (gaps `X`), MHCF-2 |
| M51 | Pseudosequence argument contract | null/empty protein, reference shorter than position 199 + signal, custom `positions` list `[7, 9]` | exceptions `ArgumentNullException` / `ArgumentException`; `[7, 9]` on `HLA99101` → `MC` (length = number of positions) | INV-11, ASSUMPTION A3 |
| M52 | md5checksum parse (fixture) | `ParseChecksumFile(md5checksum.txt)` | 10 entries; `release_version.txt` → `9236ff64fe2ff90fbe6aab4e82f28a4d`, `hla_prot_pseudo.fasta` → `e44835c33c93e531bb68968640fb603e` | IMGT-1 (format), FIXT (Appendix A) |
| M53 | md5 verification | `VerifyChecksum` over all 10 embedded fixture streams; then the same bytes with one byte flipped; unlisted name | all true; flipped byte → false; unlisted file name → false | Evidence M14, INV (integrity) |
| M54 | md5 real line [real] | inline `MD5 (Allelelist.txt) = a12bfb4eba8525ce89884c5bb944c178` | name `Allelelist.txt`, hash `a12bfb4eba8525ce89884c5bb944c178` (lower-case, 32 hex); a 31-hex or non-hex digest → `FormatException` | IMGT-1 / Evidence M14 (md5 recorded in Test Datasets) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | CRLF tolerance (INV-12) | each fixture text with `\r\n` through every parser | results equal to the LF parse (records, counts, translations; the `FT` text is not shifted by `\r`) | ASSUMPTION A7; IMGT-3 says LF only, caller files may be re-saved |
| S2 | Extra header lines and unknown FT keys | inline Allelelist with a 7th `# disclaimer:` line; hla.dat with unknown key `foo` and unknown qualifier | parsed identically; unknown header key kept in `Header` | IMGT-11, CORNER-12 |
| S3 | No header (pre-3.32.0 style) | inline Allelelist without `#` lines | parsed, `release` null | CORNER-12, IMGT-2 |
| S4 | Typing resolution (ambiguity) | `ResolveTyping("A*90:01:01:01/90:02:01:01", G/P)`; `"A*90:01:01:01/90:01:02"`; `"A*90:01:01:01/90:03"`; `"A*90:01:01:02N/90:02:01:01"` | G: `[A*90:01:01G, A*90:02:01G]`, `[A*90:01:01G]`, `[A*90:01:01G, A*90:03]`; P: `[A*90:01P, A*90:02P]`, `[A*90:01P]`, `[A*90:01P, A*90:03]`, `[A*90:01:01:02N, A*90:02P]` (distinct, input order; second and later members inherit the gene) | Evidence S4 (hand computed from fixture), ASSUMPTION A5 |
| S5 | Typing malformed | `""`, `"A*90:01:01:01//90:02"`, `"A*99:99"` | `ArgumentException`, `FormatException`, `KeyNotFoundException` (not in the database) | ASSUMPTION A6 |
| S6 | Case/whitespace tolerance of group lookups | `GetGGroup("hla-a*90:01:01:02n")` | `A*90:01:01G` | ASSUMPTION A1 |
| S7 | Suffix property exposed separately | `TryGetAllele("A*90:01:01:02N").Allele.Suffix` | `HlaExpressionSuffix.Null`; `ReduceResolution(..., 2)` has suffix None | A2, WHO-4 |
| S8 | Idempotence / composition of reduction (INV-3) | sweep of the 14 fixture names x fields 2..4 | `Reduce(Reduce(n,3),2) == Reduce(n,2)`, `Reduce(Reduce(n,k),k) == Reduce(n,k)` | WHO-1..3 |
| S9 | Streaming | `ParseDat` over a `StringReader` is lazy (first entry returned before the rest is read; test with a reader that throws after entry 1 is consumed) | first entry yielded; the exception surfaces only on advancing | design (large file 353 MB, IMGT-9) |
| S10 | Allelelist_history | inline header `HLA_ID,3660,3650` and rows `HLA00965,NA,NA` / `HLA01664,A*02:1040:01,A*02:01:08` hand-written as in the Evidence (rename) | `NA` = absent; names per release | IMGT-5, CORNER-9 (COULD if not implemented: see Open Question 3) |
| S11 | Sequence case | FASTA lower-case input, hla.dat lower-case sequence | returned upper-case | ASSUMPTION A8 |
| S12 | Stub/real name conflicts | a dat entry whose AlleleID is in Allelelist but with `0 BP` | flagged stub, record sequences null (not an error) | CORNER-2 |
| S13 | Non-HLA genes | inline `TAP1*01:01:01`, `MICB*004:01` | accepted by the list parser, no `HLA-` in `Name` | IMGT-4 (non-HLA genes present), CORNER-1 |
| S14 | Architecture | parsers take readers only (no `File`, `HttpClient`, `DateTime.Now` in the new file) | static scan of `HlaAlleleDatabase.cs` | INV-13, CORNER-14 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | DT / SV history | `HLA99001` DT lines | created `01-JAN-2099 (Rel. 3.99.0, Created, Version 1)`; `SequenceVersion 2` equals `SV   HLA99001.2` | Evidence C1 |
| C2 | Release line inside hla.dat | `CC   IPD-IMGT/HLA Release Version 3.99.0` | release string `3.99.0` exposed on entries | IMGT-1 |
| C3 | Deleted legacy names in nom file | inline `A*;020116;...` style row | name kept verbatim (legacy 6-digit) | Evidence C3, IMGT-6 |
| C4 | Pseudosequence non-A alleles | inline short synthetic E/F/G-like sequences vs reference | same contract (`X` for uncovered) | Evidence C2 |
| C5 | Property: reduction never lengthens | random valid names x fields | field count `<=` input; fields prefix | INV-3 |
| C6 | Property: md5 of any byte array verifies against its own digest line | seeded random bytes | true; one-bit change false | design |

### 4.4 External-data hand-off tests (real IPD-IMGT/HLA 3.66.0; not committed, not in the fast tier)

Run by the owner with caller-supplied release files (`IMGTHLA_DIR` environment variable), category `ExternalData`; expected values are quoted from the Evidence (CC BY-ND: single facts only). The oracle `tools/review/oracles/B29/hla_db_oracle.py` (py-ard 2.4.6 + own parsers + Biopython) is the differential reference; its `jsonl.gz` output is NOT committed (derived from CC BY-ND data; lead's licence call).

| ID | Test Case | Expected Outcome | Evidence |
|----|-----------|------------------|----------|
| X1 | `Allelelist.txt` 3.66.0 | 47 424 entries, 0 unparsed; field counts 1/2/3/4 = 312 / 26 354 / 11 297 / 9 461; suffix none 44 883, N 2072, Q 460, L 7, S 2; md5 `a12bfb4eba8525ce89884c5bb944c178` | IMGT-4, Evidence M2/M14 |
| X2 | Groups 3.66.0 | `hla_nom_g.txt` 27 830 lines, 793 coded (all three-field `G`); `hla_nom_p.txt` 1580 coded (all two-field `P`); 162 G lines contain an N member; 0 P lines contain an N member | IMGT-7 |
| X3 | Real G/P values | `A*02:01:01:01` → G `A*02:01:01G`, P `A*02:01P`; `B*07:02:01:01` → `B*07:02:01G`; `DRB1*15:01:01:01` → `DRB1*15:01:01G`; `C*07:02:01:03` → `C*07:02:01G`; `A*01:01:01:02N` → G `A*01:01:01G`, no P; `A*24:02:01:02L` → P `A*24:02P` | Evidence M5/M6, PYARD-2 |
| X4 | Retained group names | `C*02:254N` → G `C*02:10:01G`; `DPA1*02:07:01:01` → `DPA1*02:07:01G` (py-ard would give `C*02:02:37G`, `DPA1*02:02:21G`) | IMGT-7, PYARD-3 |
| X5 | Reductions vs py-ard | 406-record oracle sample: G/P equal py-ard except the 2 documented divergences (154 grouped G agree, 222 grouped P agree) | PYARD-2/3, Evidence S8 |
| X6 | hla.dat 3.66.0 | 47 622 entries = 47 424 live + 198 stubs; live AlleleIDs = Allelelist exactly; 47 176 translations = `hla_prot` records; real `HLA00001` SQ `3503 BP; 666 A; 1012 C; 1070 G; 755 T; 0 other`, exons `301..373 ... 3199..3203`, protein 365 aa starting `MAVMAPRTLLLLLSGALALTQTWAGSHSMRYFF`, CDS 1098 | IMGT-9, IMGT-8 |
| X7 | Pseudosequence on real proteins | the 11 594 A/B/C/E/F/G alleles: 11 141 exact, 448 differ only where the 2020 table has `X`, 5 differ at partial edges; `HLA-A*02:01` → `YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA`, `HLA-A*01:01` → `YFAMYQENMAHTDANTLYGIIYDRDYTWVARVYRGYA`, `HLA-B*07:02` → `YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA`, `HLA-C*07:02` → `YDSGYREKYRQADVSNLYGLRSDDSYTLAALAYTWYA`, `HLA-E*01:01` → `YHSMYRESADTIFVNTLYGLWHEEFYSSAEQAYTWYA` | PSEUDO, MHCF-2 |
| X8 | Release md5 round trip | all downloaded files verify against the release `md5checksum.txt` | IMGT-1, Evidence S7 |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No tests for an IMGT/HLA database reader exist (class does not exist yet).
- HLA name parsing / LOH tests exist for ONCO-HLA-001: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_HlaAnalysis_Tests.cs` (+ fuzz/property files `Fuzzing/OncologyHlaFuzzTests.cs`, `Properties/OncologyProperties.cs`, `Metamorphic/OncologyMetamorphicTests.cs`, `Combinatorial/OncologyCombinatorialTests.cs`); they stay untouched. `Unit/TestData_CorpusLayout_Tests.cs` must stay green (the new fixtures are not `*.jsonl*`; no pair conflict).
- Fixtures are read as embedded resources through `Helpers/OracleData.Open("<file name>")` (name-suffix lookup; all fixture names are unique across `TestData`: `hla.dat`, `hla_nom.txt`, `hla_nom_g.txt`, ...). Required csproj lines (not added by this phase): `<EmbeddedResource Include="TestData\Hla\*.txt" />`, `...\*.fasta`, `...\*.dat`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M54, S1-S14, C1-C6 | ❌ Missing | new unit |
| X1-X8 | ❌ Missing | external-data hand-off package (README, Definition of Done) |
| Allele-name parsing (delegated) | ✅ Covered | ONCO-HLA-001 tests |

### 5.3 Consolidation Plan

- **Canonical files** (`tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/`): `HlaAlleleDatabase_ReleaseAndLists_Tests.cs` (M1-M7, M25-M27, M52-M54, S2, S3, S10, S13), `HlaAlleleDatabase_Reduction_Tests.cs` (M8-M12, S7, S8, C5), `HlaAlleleDatabase_Groups_Tests.cs` (M13-M24, S4-S6), `HlaAlleleDatabase_Fasta_Tests.cs` (M28-M31, S11), `HlaAlleleDatabase_Dat_Tests.cs` (M32-M46, S9, S12, C1-C3), `HlaAlleleDatabase_Pseudosequence_Tests.cs` (M47-M51, C4), `HlaAlleleDatabase_Robustness_Tests.cs` (S1, S14, C6); external `HlaAlleleDatabase_RealRelease_External_Tests.cs` (X1-X8, category `ExternalData`).
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| (to be filled after U4) | | |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1-M54, S1-S14, C1-C6, X1-X8 | ❌ | to be written in U4 | pending |

**Total items:** 82 (54 + 14 + 6 + 8)
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 82 (to be resolved in U4/U5)

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| (after U5) | | |

---

## 6. Assumption Register

**Total assumptions:** 8 (3 inherited from the Evidence: A1-A3; 5 design decisions of this spec: A4-A8)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Lookup accepts `HLA-`-prefixed, mixed-case, whitespace-padded names; IMGT list files never carry `HLA-`; **decision: accepted** (normalised like ONCO-HLA-001 `HlaAllele.Name`); exact full-name matching still required after normalisation | M11, M23, S6 |
| A2 | Reduction of a suffixed allele. **Decision:** the expression suffix belongs to the specific allele, not to a field; a reduction that shortens the name **drops the suffix** (`A*01:01:01:02N` → `A*01:01`, as py-ard `lgx`), a reduction that does not shorten it (requested fields >= field count) returns the name unchanged **including the suffix** (`A*90:01:01:02N` at 4 fields; `B*91:02:01Q` at 3). The suffix is always exposed separately on the parsed allele. No source mandates either policy | M10, M22 (P ungrouped), S7, INV-4 |
| A3 | Pseudosequence by pairwise mapping to an A*02:01 reference (BLOSUM62, gap -10/-1, free end gaps), not by the clustalo MSA mhcflurry used; reference and signal-peptide length are caller parameters (default 24); identical to the table on 11 141 / 11 594 real alleles (PSEUDO). **Decision:** the hook is documented as an A*02:01-anchored derivation; tests use a synthetic 270-aa reference | M47-M51, X7 |
| A4 | List-form names (no `HLA-`) are parsed by reusing `OncologyAnalyzer.ParseHlaAllele`: parse as-is, if it fails and the text has no `HLA-` prefix retry with `HLA-` prepended. Valid if all 47 424 real names parse (X1; Evidence: regex parses all) | M3-M7 |
| A5 | Ungrouped alleles (and N alleles for P) are returned as themselves by `ReduceToGroup` / `ResolveTyping` (py-ard behaviour); `GetGGroup`/`GetPGroup` return null | M22, S4 |
| A6 | Malformed input → `FormatException` with the 1-based line number in the message; unknown allele in a typing → `KeyNotFoundException`; the IMGT docs specify no error behaviour | M17, M27, M31, M44, M46, S5 |
| A7 | CRLF input is tolerated (INV-12); sources specify LF only | S1 |
| A8 | Sequences are returned upper-case (hla.dat is lower-case, FASTA upper-case) | M34, S11 |

---

## 7. Open Questions / Decisions

1. Project reference: `Seqeron.Genomics.Oncology` does not reference `Seqeron.Genomics.IO` (where `EmblParser.ReadRecords`, `FeatureLocationHelper` handle `<`/`>`, `join` and multi-line locations, and `FastaParser` live). U5 either adds the reference (preferred: no duplicate parser) or the new file contains a minimal line reader. Either way the TestSpec rows are unchanged. Translation goes through `Translator` (Core, already referenced).
2. csproj: add the `EmbeddedResource` lines of §5.1 (outside this phase's files).
3. `Allelelist_history.txt` (S10): decide in U5 whether a parser is built (112 columns x 47 504 rows in 3.66.0) or the row stays COULD.
4. Whether the lead wants to commit the oracle `jsonl.gz` of the real release (licence call, Evidence "Dataset: oracle jsonl.gz"): the X-tests use quoted single values instead.
5. MCP tool exposure (U7) of the reader: handles of MCP-WORKSPACE-001 for the large files; not part of this spec.

---

## Appendix A. Fixture hand computations (generator: `tools/review/oracles/B29/hla_db_fixture_oracle.py`, independent of the C# code; `--check` fails if the committed bytes drift)

**Alleles** (`Allelelist.txt`, 14 rows): HLA99001 `A*90:01:01:01`; HLA99002 `A*90:01:01:02N`; HLA99003 `A*90:01:02`; HLA99004 `A*90:02:01:01`; HLA99005 `A*90:02:01:02L`; HLA99006 `A*90:03`; HLA99007 `B*91:01:01:01`; HLA99008 `B*91:02:01Q`; HLA99009 `MICA*090:01`; HLA99010 `A*90:04:01:01`; HLA99011 `A*90:05:01:01`; HLA99012 `A*90:06:01:01`; HLA99013 `B*91:03:01`; HLA99014 `HFE*902`.

**Groups** (`hla_nom_g.txt` / `hla_nom_p.txt`): G: `A*90:01:01:01/90:01:01:02N/90:01:02` → `90:01:01G`; `A*90:02:01:01/90:02:01:02L` → `90:02:01G`; `B*91:02:01Q/91:03:01` → `91:01:01G` (retained name, `91:01:01:01` ungrouped); all others ungrouped. P: `A*90:01:01:01/90:01:02` → `90:01P`; `A*90:02:01:01/90:02:01:02L` → `90:02P`; `B*91:01:01:01/91:03:01` → `91:01P`; no line for the N allele `A*90:01:01:02N`; `B*91:02:01Q` ungrouped. Hence: N allele G yes / P no; B*91:02:01Q G `B*91:01:01G`, P none.

**Reduction** (field prefix; suffix dropped iff shortened): `A*90:01:01:01` -> 3: `A*90:01:01`; 2: `A*90:01`. `A*90:01:01:02N` -> 4 `A*90:01:01:02N`; 3 `A*90:01:01`; 2 `A*90:01`. `B*91:02:01Q` -> 3 `B*91:02:01Q`; 2 `B*91:02`. Real `A*02:01:01:01` -> `A*02:01:01`, `A*02:01`.

**CDS and exon arithmetic.** Peptide P1 (70 aa) = `MKTAYIAKQRQISFVKSHFSRQLEEDLGLIEGPAGWHNPDCVTTMSRYLDGIPQLKGAWYRVNEHFSTDP`; CDS = first codon in TCAG order of the standard code per residue + `TAA` = (70 + 1) x 3 = **213 nt**; exon lengths 33, 45, 36, 39, 30, 30 (sum 213); genomic = 12 UTR + exons + introns 96, 74, 102, 80, 98 (sum 450) + 10 UTR = 685, so exons start at 13, 142, 261, 399, 518, 646 (13+33+96 = 142; 142+45+74 = 261; 261+36+102 = 399; 399+39+80 = 518; 518+30+98 = 646) and end at 45, 186, 296, 437, 547, 675; CDS = `join(13..45,142..186,261..296,399..437,518..547,646..675)` (58 chars, one FT line); CDS begins `ATGAAAACT`, ends `GATCCTTAA`. Real location check: 73 + 270 + 276 + 276 + 117 + 33 + 48 + 5 = 1098 = 366 x 3.
Null allele HLA99002: codon 20 (CDS nt 58-60, inside exon 2 which spans CDS nt 34-78) `TCT` (S) -> `TAA`; protein = first 19 residues `MKTAYIAKQRQISFVKSHF`; genomic length 685.
Partial HLA99011: P3 = `GSHSMRYFVTSVSRPGRGEPRFIAVGYV` (28 aa) = 84 nt, preceded by 1 filler nt for `/codon_start=2`: CDS 85 nt = 46 + 39 (`join(<1..46,59..>97)`, intron 47..58, sequence 97 nt); translation after dropping nt 1 = 28 aa, no stop.
Pseudo HLA99012: `join(1..60,80..120)` = 60 + 41 = 101 nt, sequence 120 nt.
MICA HLA99009: P5 = `MRLLPALLCLVLGTAAQVSA` (20 aa), CDS 63 nt = 30 + 33 (`join(8..37,52..84)`), sequence 93 nt.
SQ counts (A/C/G/T, other 0): HLA99001 185/156/155/189 (=685); HLA99002 187/155/155/188 (=685); HLA99011 11/16/25/45 (=97); HLA99012 30/24/38/28 (=120); HLA99009 20/15/19/39 (=93). Lengths: FASTA gen 685, 685, 93, 120; nuc 213, 213, 63; prot 70, 19, 20, 28. Wrapping: 213 = 60+60+60+33; 70 = 60+10; translation FT lines 45 + 25.

**Pseudosequence fixture** (`hla_prot_pseudo.fasta`): reference `HLA99101` = 24-aa synthetic signal peptide `MKTLLLTLVVVTIVCLDLGYTGSA` + 246 random residues (seed 777) = 270 aa; precursor index = mature + 24; reference result `MCLEDVMEGVWSWKASPPNCCLQFDKVHGSQKDTDWT`. Edits (by construction, then cross-checked by a BLOSUM62 global alignment, open -10 / extend -1, free end gaps, Biopython 1.89): `HLA99102` substitutions at mature 7, 45, 102, 171, 199 (to `W`, `W`, `W`, `Y`, `W`) and at 30 (not a position) -> `WCLWDVMEGVWSWKASPPNCCLWFDKVHGSQKDTDYW`; `HLA99103` residue 36 deleted -> unchanged result (positions 45.. shift by -1 and are followed); `HLA99104` residue 59 deleted -> 5th character `X`; `HLA99105` truncated after mature 150 (174-aa precursor) -> the 8 positions 152..199 are `X`; `HLA99106` 2 residues `WH` inserted after mature 100 -> positions >= 102 shift +2 and are followed, result unchanged.

**md5** (`md5checksum.txt` content, bytes as committed): `Allelelist.txt` aaf7d0eb163dad36dafc40ad0234ec6b; `hla.dat` b141c50d208bf4e5863705caaaf837aa; `hla_gen.fasta` e16edc99c5cc0d55660bdcdb1c2a336e; `hla_nom.txt` 08dc0591f91c9f4b6b3a4c461dbbc6d8; `hla_nom_g.txt` b5108b909fffd2630224ed99ec77830d; `hla_nom_p.txt` de185b02873bd4d586c4b631ed81f2da; `hla_nuc.fasta` 60bfe6552653b842eb457770f77102a2; `hla_prot.fasta` f6b43562f26af3b7bec1a6b7cd0dc4b0; `hla_prot_pseudo.fasta` e44835c33c93e531bb68968640fb603e; `release_version.txt` 9236ff64fe2ff90fbe6aab4e82f28a4d.

---

## Change History

- **2026-12-23**: Initial TestSpec (U3, batch B29); fixtures and generator added in U2.
