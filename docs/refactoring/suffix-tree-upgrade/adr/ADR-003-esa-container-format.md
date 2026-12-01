# ADR-003: ESA persistent container (a separate format kind next to v6)

Status: **implemented and measured in S1a / S1b (2026-11-23)** (written as "proposed" in work package S1-0, 2026-11-03; the stages that implement it were authorised by the owner, see `PROGRESS-S1.md`; status line corrected after the review of 1b.10, finding R07). Contract: [ADR-001](ADR-001-index-contract.md). Construction and LCP encodings: [ADR-002](ADR-002-sa-construction.md). Paths are repo-relative, `file:line` at commit `b0922125`. **UNVERIFIED** = not checked against code or a measurement.

**Amendment 2026-11-18 (owner decisions, ADR-004 section 6c; the four gaps found by work package 1b.7b):** (1) TEXT codec 4 is defined (section 4, note below the table; the layout of the verified prototype file, changed in no byte); (2) `TEXT_SHA256` is the SHA-256 of the code units as **bytes** (one byte per code unit) for codecs 1, 2 and 4 and UTF-16LE for codec 3 (section 3); (3) the symbol counts have their own optional section kind 13 `COUNTS` (section 4); (4) the width of codec 4 is `b = max(1, ceil(log2 SIGMA))`, i.e. 3 bits for sigma 5-8. Validation at level `Header` is extended accordingly (section 6).

**Amendment 2026-11-19 (work package 1b.7f; defaults taken by the orchestrator under the owner's scope decision of the same day, reversible; they make this ADR say what the verified writer of 1b.7e and the reader of 1b.7f do, and change no behaviour of either):** (1) `HEADER_CRC32C` is the CRC-32C over the header bytes `[0, 124)` followed by the section table (`64 x SECTION_COUNT` bytes) with the four CRC bytes **left out of the stream**; the other reading ("the CRC field treated as zero", four zero bytes in the stream) gives another value (section 3). (2) `LRS_RANK` is the **left bound `lb`** of the lcp-interval of value `LRS_DEPTH` that closes first (the engine's `EsaStatistics.LrsRank`): the longest repeated substring is `text[SA[LRS_RANK] .. +LRS_DEPTH)` and `LCP[LRS_RANK + 1] = LRS_DEPTH`; the wording "first rank `r` with `LCP[r] == LRS_DEPTH`" of the first version is **one off** (that rank is `lb + 1`); `-1` when `LRS_DEPTH` is 0 (section 3). (3) The section table lists the sections in **file (offset) order**; a reader does not rely on it. (4) `ELEM_WIDTH` and `COUNT` as written: `ALPHABET` `ELEM_WIDTH` 2, `COUNT` = SIGMA; `COUNTS` `ELEM_WIDTH` 8, `COUNT` = SIGMA; `LCP_OVERFLOW` `COUNT` = the number of (rank, value) pairs and `ELEM_WIDTH` = `2 x POS_WIDTH` (the bytes of one pair, 8), codec 1; `BUILD_INFO` `COUNT` = the number of lines, `ELEM_WIDTH` 0; `LCP` `COUNT` = n + 1 with `PARAM0` the number of overflow entries (section 4). (5) `CHILD` **codec 1 is layout A, `Packed`**; the `Tagged` layout has no codec id in format 1.0, the end-to-end builder refuses it for a container and a reader refuses an unknown codec of a required section (section 4). (6) **`PSI` is kind 12**, optional (`REQUIRED` clear, `HAS_CRC` set), `COUNT` = n + 1, `ELEM_WIDTH` = `POS_WIDTH`, codec 1, `PARAM0` = the **primary row** (the row `r` with `SA[r] = 0`), `PARAM1` = 0, **`PSI[i] = ISA[SA[i] + 1]`**, `PSI[0] = 0` (the empty suffix has no successor; the successor of the last suffix is the empty suffix, rank 0) (section 4). (7) Validation rules that the reader enforces and the first version left implicit (section 6): the file ends with its last section (`FILE_SIZE` is that end); the bytes of the header page after the section table, the reserved words and every byte outside the section payloads are zero (the bytes between the sections are checked at level `Sections`, the rest at `Header`); the flag bits other than `REQUIRED` and `HAS_CRC` are zero; kinds 7-10 and every kind not listed are ignored when `REQUIRED` is clear and refused (`NotSupportedException`) when it is set; `TEXT_SHA256` of 32 zero bytes means "not recorded"; a position width of 8 and the codecs of `TEXT`, `LCP` and `CHILD` other than 4, 1-3 and 1 are `NotSupportedException` in 1b.7f (the container can hold them, this reader does not read them yet).

**Amendment 2026-11-19 (work package 1b.9a; a default taken by the orchestrator under the owner's requirement of the same day, "find the cause and fix it", reversible: codec 1 stays readable and writable, the reader and the writer choose by the `CODEC` field and a builder option):** `CHILD` has a **second codec**. **Codec 2 is layout A with the kind of a field in bits 30-31 of the 4-byte cell** (0 empty, 1 next l-index, 2 up field, 3 down field) and the rank in bits 0-29: the file form of the in-memory `TaggedChild` of prototype P3, for a text of **at most 2^30 - 1 symbols**; `ELEM_WIDTH` 4, `COUNT` = n + 1, `REQUIRED`, `HAS_CRC`; a next link is stored for every l-index that has a successor (also when it is `k + 1`; codec 1 leaves that cell empty). A reader needs no LCP read to tell the kind of a field, and the descent of a container touches about 15 % fewer cache lines and pages per query than with codec 1 (ADR-004 section 5a, 1b.9a). The writer writes codec 2 for a text of at most 2^30 - 1 symbols and codec 1 above it (option `ChildCodec`, default automatic; requesting codec 2 above the limit is refused); a reader reads both. **Validation:** at level `Header` any `CHILD` codec other than 1 and 2 is `NotSupportedException` (the section is required), and codec 2 with `TEXT_LEN` above 2^30 - 1 is damage; at level `Structure` the child table is compared with the one the LCP array defines **in the layout of its codec**; the access mode is unchanged (every rank that a walk takes from the table must increase and stay inside its interval, a child must be deeper than its parent). `BUILD_INFO` names the layout (`child=layout A, tagged` or `child=layout A, packed`). Containers written by 1b.7e and 1b.7f (codec 1) stay valid and are read unchanged.

**Amendment 2026-12-02 (work package S2.7; the format of ADR-005 section 6 and 6.1 as built, the defaults of the owner's scope decision of 2026-11-24, reversible):** the container has a **minor version 1** (SESA 1.1). (1) `POS_WIDTH` is 4 or 5 (8 stays `NotSupportedException`, naming what the reader reads); a text of at most `IndexLimits.MaxContainer4` = 2^32 - 4 symbols fits 4 bytes, a text of at most `IndexLimits.MaxContainer5` = 2^40 - 4 symbols fits 5; the writer of a container chooses the width once from n (4 up to 2^32 - 4, 5 above, no hybrid), the reader opens either width for any n that the width holds. (2) The sections `SA`, `CHILD`, `PSI`, `RMQ` have `ELEM_WIDTH` = `POS_WIDTH`; at width 5 they and `LCP_OVERFLOW` (`ELEM_WIDTH` 10: a pair is two 5-byte fields) end with 3 bytes of zero padding that belong to the payload (`LENGTH` = `ELEM_WIDTH x COUNT + 3`; the Header level checks the length and that the 3 bytes are zero); `CHILD` codec 2 (tagged) does not exist at width 5. (3) `LCP` codec 4 (64-bit entries, `ELEM_WIDTH` 8, no escape, `PARAM0` 0, no `LCP_OVERFLOW`) is read; codec 3 holds `LRS_DEPTH` up to 2^32 - 2, a longer repeat needs codec 4. (4) **The version word:** a container that uses 5-byte positions or LCP codec 4 is written as 1.1 and a reader of 1.1 refuses it with minor 0 as damage; a container that says exactly 1.1 uses a feature of 1.1 (those two, or a section of kind 14 `DOCMAP` or 15 `CHILD_ESC`, which this reader ignores and a reader of 1.0 ignores); a later minor is opened (a reader of the major version ignores what it does not know); **a container that fits 4-byte positions and uses no feature is written as 1.0 byte for byte as before** (the 12 reference containers of `analysis/s1b-handoff/reference_hashes.tsv`). (5) A reader of 1.0 refuses a container of width 5 at the width (`POS_WIDTH is 5: 4 or 8`, `InvalidDataException`) and one with LCP codec 4 at the codec (`NotSupportedException`); `tests/SuffixTree/SuffixTree.Esa.Tests/External/Frozen/Sesa10HeaderReader.cs` is a frozen copy of that reader and the golden files `tests/SuffixTree/SuffixTree.Esa.Tests/Golden` (a v6 tree, four containers of 1.0, their four twins of 1.1) are opened by every build of the family. The builder writes 4-byte positions only (owner decision O2 of ADR-005); a container of 5-byte positions is made by the re-encoder of the tests and by a tool that the owner may later ask for.

## 1. Decisions and constraints

* The ESA container is a **separate kind** with its own magic; the v6 suffix-tree format and its loader stay untouched and readable (owner decision; PROCESS.md rule 2).
* Managed only: files are read through `MemoryMappedFile` (BCL) and plain `FileStream`/`RandomAccess`; **no P/Invoke and no `madvise`/prefetch hints** (the v6 provider uses `LibraryImport`/`posix_madvise` for advisory prefetch, `MappedFileStorageProvider.Prefetch.cs:23-76`; the ESA reader does not copy that).
* Positions are 64-bit in the contract ([ADR-001](ADR-001-index-contract.md) section 8), so the container carries a position width of 4 or 8 bytes instead of fixing `int` (v6 fixes `int32` text length and node count, `PersistentConstants.cs:57,63`).
* Immutable, read-only, zero-copy mapped access, thread-safe concurrent readers. Same file content for the same input and options (deterministic writer: no timestamps, no random ids) so that S5 can assert byte-identical serial and parallel builds.

## 2. Identification

| Item | Value |
|---|---|
| Kind name | **SESA** ("Seqeron enhanced suffix array"), format version 1.0 |
| Magic (8 bytes at offset 0) | `89 53 45 53 41 0D 0A 1A` = `0x89 'S' 'E' 'S' 'A' CR LF SUB` (PNG-style: high bit set, line-ending bytes catch text-mode corruption). As a little-endian `int64`: `0x1A0A0D4153455389` |
| Recommended file extension | `.sesa` (v6 documentation uses `.suffix`, `SuffixTree.Persistent/README.md`; no extension is enforced anywhere) |
| v6 magic for comparison | `PersistentConstants.MAGIC_NUMBER = 0x5452454558494646` (`PersistentConstants.cs:33`), read with `ReadInt64` and compared at `PersistentStorageHeaderValidation.cs:92,117` |
| Documentation defect found | the v6 constant is commented and documented as ASCII `"SUFFIXTR"` (`PersistentConstants.cs:33`, README table) but decodes to `"TREEXIFF"` (big-endian) / bytes `46 46 49 58 45 45 52 54` ("FFIXEERT", little-endian write; write path inspected in the S1-0 review: `PersistentSuffixTreeBuilder.FinalizePipeline.cs:83` calls `IStorageProvider.WriteInt64`, which `MappedFileStorageProvider.cs:146` stores natively and `HeapStorageProvider.cs:121` stores with `WriteInt64LittleEndian`, so the file bytes are these on every little-endian host). The two magics differ in every byte, so dispatch is unaffected. The text is an S0 documentation item, not touched here |

## 3. File layout

```
[ header page: 4096 bytes = 128-byte header + section table (up to 62 entries) + zero padding ]
[ sections, each starting at a 64-byte aligned offset; sections >= 1 MiB at a 4096-byte aligned offset ]
```
All integers little-endian. Elements are naturally aligned. No pointers inside the file, only indices, so the file is position independent. Section order written by v1: TEXT, ALPHABET, COUNTS, SA, LCP, LCP_OVERFLOW, CHILD, BUCKET, NEXTSYM, ISA, RMQ, BUILD_INFO (gaps are zero padding).

### Header (128 bytes)

| Offset | Size | Field | Meaning |
|---|---|---|---|
| 0 | 8 | `MAGIC` | section 2 (written **last**, section 6) |
| 8 | 2 | `VERSION_MAJOR` | 1 |
| 10 | 2 | `VERSION_MINOR` | 0 |
| 12 | 4 | `ENDIAN_PROBE` | `0x01020304` stored little-endian (bytes `04 03 02 01`) |
| 16 | 8 | `TEXT_LEN` | `n` (uint64) |
| 24 | 8 | `NODE_COUNT` | logical `NodeCount` of the terminated tree (ADR-001 section 4); equals the Ukkonen tree's value |
| 32 | 8 | `FILE_SIZE` | expected file length, validated on open (as v6 `SIZE`, `PersistentConstants.cs:73`) |
| 40 | 8 | `SECTION_TABLE_OFFSET` | 128 |
| 48 | 4 | `SECTION_COUNT` | <= 62 |
| 52 | 4 | `SECTION_ENTRY_SIZE` | 64 |
| 56 | 8 | `LRS_DEPTH` | longest repeated substring length (0 if none) |
| 64 | 8 | `LRS_RANK` | **amended 2026-11-19:** the left bound `lb` of the lcp-interval of value `LRS_DEPTH` that closes first (`LongestRepeatedSubstring = text[SA[LRS_RANK] .. +LRS_DEPTH)`, `LCP[LRS_RANK + 1] = LRS_DEPTH`), `-1` if `LRS_DEPTH` is 0 (the first wording, "first rank `r` with `LCP[r] == LRS_DEPTH`", is `lb + 1`: one off); O(1) `LongestRepeatedSubstring`, like v6 `DEEPEST_NODE`/`LRS_DEPTH`, `PersistentConstants.cs:87,93` |
| 72 | 4 | `POS_WIDTH` | 4 or 8: byte width of SA, ISA, CHILD and BUCKET entries; 4 requires `n + 1 <= 2^32 - 1` |
| 76 | 4 | `SIGMA` | number of distinct code units in the text |
| 80 | 32 | `TEXT_SHA256` | SHA-256 of the text's code units, zeros if not requested. **Amended 2026-11-18:** one byte per code unit for codecs 1, 2 and 4 (every code unit is below 256: the PH0 stream hashes the input bytes as they are read); UTF-16LE code units for codec 3 (the same payload as `SuffixTreeSerializer`, `README.md` "Serialization Format v2"). A fingerprint in the v6 style for a byte text, if ever wanted, is a separate field |
| 112 | 8 | `BUILD_FLAGS` | bit 0: SA is sentinel-augmented (`SA[0] = n`); always 1 in v1 |
| 120 | 4 | reserved | 0 |
| 124 | 4 | `HEADER_CRC32C` | CRC-32C over bytes `[0,124)` followed by the whole section table, the four CRC bytes **left out** (amendment 2026-11-19: the stream is `header[0..124) ++ table`, not a stream with four zero bytes in the place of the CRC) |

### Section entry (64 bytes, at `128 + 64*i`)

| Offset | Size | Field | Meaning |
|---|---|---|---|
| 0 | 4 | `KIND` | section 4 |
| 4 | 4 | `FLAGS` | bit 0 `REQUIRED` (a reader that does not know the kind must refuse the file), bit 1 `HAS_CRC` |
| 8 | 8 | `OFFSET` | absolute file offset, aligned as above |
| 16 | 8 | `LENGTH` | payload bytes (padding excluded) |
| 24 | 8 | `COUNT` | number of elements |
| 32 | 4 | `ELEM_WIDTH` | bytes per element (0 for non-array payloads) |
| 36 | 4 | `CODEC` | kind specific |
| 40 | 8 | `PARAM0` | kind specific |
| 48 | 8 | `PARAM1` | kind specific |
| 56 | 4 | `CRC32C` | CRC-32C of the payload when `HAS_CRC`, else 0 |
| 60 | 4 | reserved | 0 |

## 4. Section kinds (v1)

| Kind | Name | Required | Content |
|---|---|---|---|
| 1 | `TEXT` | yes | `COUNT = n`. Codec 1: one byte per code unit, identity (code units < 256: ASCII, Latin-1, DNA, protein). Codec 2: dense order-preserving rank bytes, needs `ALPHABET` (any text with <= 256 distinct code units). Codec 3: UTF-16LE `ushort`. Codec 4: dense symbols packed with b bits, `b = max(1, ceil(log2 SIGMA))` in `PARAM0`, needs `ALPHABET` (amendment 2026-11-18; layout in the first note below the table) |
| 2 | `ALPHABET` | if codec 2, codec 4 or `BUCKET` | sorted distinct code units, `uint16` each, `COUNT = SIGMA`, `ELEM_WIDTH` 2, codec 1 (amendment 2026-11-19) |
| 3 | `SA` | yes | `COUNT = n + 1`, width `POS_WIDTH`, `SA[0] = n`, codec 1 plain |
| 4 | `LCP` | yes | `COUNT = n + 1`. Codec 1: `U8` (escape value 255), codec 2: `U16` (escape 65535), codec 3: `U32`, codec 4: `U64`. `PARAM0` = number of overflow entries. `LCP[0] = LCP[1] = 0` |
| 5 | `LCP_OVERFLOW` | iff `PARAM0 > 0` | sorted pairs `(rank, value)`, each field `POS_WIDTH` bytes, for the entries equal to the escape value; **as written (amendment 2026-11-19):** `COUNT` = the number of pairs, `ELEM_WIDTH` = `2 x POS_WIDTH` = 8 (one pair), codec 1, `REQUIRED` set |
| 6 | `CHILD` | yes | child table, width `POS_WIDTH`, `COUNT = n + 1`. Codec 1: Abouelhoda-style single-array packing of `up/down/nextlIndex`; prototype P3 (WP 1b.1 / 1b.2, 2026-11-09) measured two 4-byte layouts, `Packed` (field kind told apart by LCP comparisons, positions up to the width of the entry) and `Tagged` (two tag bits, positions up to 2^30 - 1 in a 4-byte entry); both are <= 4.1 B/char and faster than the 3-array reference, `Tagged` is 8-18 % faster; the container codec is chosen in WP 1b.7 (see the Log of PROGRESS-S1.md for the numbers and the size argument). Further layouts get new codec ids without a format bump. **Amendment 2026-11-19: codec 1 is layout A, `Packed`** (the layout the verified builder writes); `Tagged` has no codec id in format 1.0 and a builder that is asked for it refuses; a reader refuses an unknown codec of this required section. **Amendment 2026-11-19 (1b.9a): codec 2 is layout A tagged** (kind in bits 30-31, rank in bits 0-29, texts up to 2^30 - 1 symbols; see the amendment at the top); the writer writes it by default for such texts |
| 7 | `BUCKET` | no | first-`k`-symbol table: `PARAM0 = k`, `PARAM1 = number of dense symbol codes`, `COUNT = sigma^k + 1` first ranks, width `POS_WIDTH`. Default `k` = largest with `sigma^k * POS_WIDTH <= n/2` bytes (DNA, 10 Mbp: `k = 10`, 4 MB) |
| 8 | `ISA` | no (navigation pack) | `COUNT = n + 1`, width `POS_WIDTH`; `ISA[SA[i]] = i` for text positions, `ISA[n] = 0` |
| 9 | `RMQ` | no (navigation pack) | range-minimum / previous- and next-smaller helper over `LCP`: `PARAM0` = block size, codec 1 = block minima + sparse table, in-block scan (about 0.3-0.5 B/char, UNVERIFIED) |
| 10 | `NEXTSYM` | no (fast child lookup) | `NEXTSYM[i] = text[SA[i] + LCP[i]]` (dense code), 1 byte (2 for codec 3), `COUNT = n + 1` |
| 11 | `BUILD_INFO` | no | UTF-8 `key=value` lines: tool version, git commit of the writer, SA-IS variant, options. No timestamps. As written (amendment 2026-11-19): facts about the output only (format, writer, algorithm, n, sigma, text codec and bits, LCP kind and the number of overflow entries, child layout, PSI yes / no), `COUNT` = the number of lines, `ELEM_WIDTH` 0, codec 1 |
| 12 | `PSI` | no | **defined by amendment 2026-11-19** (proposed by ADR-004 section 3.3, E9 and the 1b.7e entry of section 5a): the Psi array of the navigation pack, `COUNT = n + 1`, `ELEM_WIDTH = POS_WIDTH`, codec 1, `REQUIRED` clear, `HAS_CRC` set, `PARAM0` = the primary row (`SA[PARAM0] = 0`), `PARAM1` = 0; `PSI[i] = ISA[SA[i] + 1]`, `PSI[0] = 0` (and `PSI[ISA[n-1]] = 0`: the successor of the last suffix is the empty suffix at rank 0); a reader that does not know the kind ignores it |
| 13 | `COUNTS` | no | **amendment 2026-11-18:** the symbol counts `C[]` of the dense codes (PH3 starts its bucket offsets from them, PH6 reads them): `COUNT = SIGMA`, `ELEM_WIDTH` = 8 (`uint64`), entry `s` = the number of text positions that hold the symbol `s`; their sum equals `n`. Written with `REQUIRED` clear (a reader that does not know the kind ignores it) |
| 14-4095 | reserved | - | S3 document map, S4 reversed-text link, S7 BWT / wavelet / samples |
| >= 2^28 | private | - | experiments; always written with `REQUIRED` clear |

Notes:
* **`TEXT` codec 4: dense symbols packed with b bits (amendment 2026-11-18, owner decision; the layout of the verified prototype `.pk` file of E3-E8, changed in no byte).** Needs `ALPHABET` (as codec 2: the symbol `s` is the `s`-th smallest distinct code unit; only text whose code units are all below 256 is eligible). `b = max(1, ceil(log2 SIGMA))`, 1 <= b <= 8 (2 bits for sigma <= 4, 3 bits for sigma 5-8, 4 bits for sigma 9-16), is stored in `PARAM0` (`bits_per_symbol`); `PARAM1` = 0; `COUNT = n`; `ELEM_WIDTH` = 0 (the payload is not an array of whole bytes). Layout: one big-endian bit stream, symbol `i` in the stream bits `[i*b, (i+1)*b)`, the first bit of a byte is its most significant bit; the unused low bits of the last data byte are zero; **64 zero bytes follow the data and belong to the payload**, so `LENGTH = ceil(n*b/8) + 64` and a reader may load 8 bytes (or, for the 256-bit compare, 41 bytes) at the byte of any symbol `i <= n`; a read at or beyond `n` yields the symbol 0. Validation at level `Header` replaces `COUNT * ELEM_WIDTH == LENGTH` by `LENGTH == ceil(COUNT * PARAM0 / 8) + 64`, `1 <= PARAM0 <= 8`, `2^PARAM0 >= SIGMA`, the unused bits and the 64 padding bytes zero (O(1): a reader reads 65 bytes). Level `Sections`: the CRC-32C covers the whole payload including the padding. Level `Structure`: every symbol is below SIGMA and the symbol counts equal those of a recount.
* The navigation pack (`ISA`, `RMQ`) is optional because the suffix-link decision of [ADR-001](ADR-001-index-contract.md) section 5 makes it needed only by the matching-statistics family; when absent the engine builds it lazily in memory (never writes to a read-only mapping).
* Everything dense is a plain array so an engine can wrap the mapping as `ReadOnlySpan<T>` for `count <= int.MaxValue` or as a pointer-plus-`long` view (`SaView<T>`) beyond.

## 5. Size budget (index bytes per input character, text included)

| Section | Random DNA 10 Mbp (this gate) | Worst case |
|---|---|---|
| `TEXT` | 1.0 | 2.0 (UTF-16 codec 3) |
| `SA` (4-byte) | 4.0 | 4.0 (8.0 with `POS_WIDTH` 8) |
| `LCP` | 1.0 (U8, escapes ~0) | 4.0 (`a^n`, U32) |
| `CHILD` | 4.0 | 4.0 |
| `BUCKET` | <= 0.4 | <= 0.5 by construction |
| **Core** | **about 10.4** | about 14.5 |
| `ISA` | 4.0 | 4.0 |
| `RMQ` | about 0.4 | about 0.4 |
| **Full (Core + navigation pack)** | **about 14.8** | about 18.9 |
| + `NEXTSYM` | +1.0 = about 15.8 (still <= 16) | +1.0 |

The 16 B/char gate is defined on random DNA (PLAN.md:83: expected about 10 for the core). The table shows Core about 10.4 and Full about 14.8-15.8 on the gate input (estimates from array sizes, UNVERIFIED until the harness measures real files); adversarial inputs exceed 16 and are reported per class, not hidden. Compared with v6: 56.2 B/char for the same input (`BENCHMARK.md:23`).

## 6. Integrity, validation and trust

| Level | Cost | Checks |
|---|---|---|
| `Header` (default `Open`) | O(sections), cold open of the order of milliseconds like v6 (4.84 ms, `BENCHMARK.md:177`) | magic, version major, endian probe, header CRC, `FILE_SIZE == actual length`, every section inside the file, aligned, non-overlapping, `COUNT * ELEM_WIDTH == LENGTH` (TEXT codec 4: `LENGTH == ceil(COUNT * PARAM0 / 8) + 64` instead, section 4), required sections present and consistent with `TEXT_LEN`, `POS_WIDTH`, `SIGMA`, codec/alphabet agreement, `COUNTS` (when present) sums to `TEXT_LEN` |
| `Sections` | O(file size) (CRC-32C by hardware intrinsics where available, slice-by-8 managed fallback; both give the same value) | + every `HAS_CRC` payload |
| `Structure` | O(n) | + `SA` is a permutation of `0..n` with `SA[0] = n` (bitmap); `LCP` recomputed with the Phi pass of ADR-002 section 4 and compared; adjacent-rank order check using `LCP` (`text[SA[i-1]+LCP[i]] < text[SA[i]+LCP[i]]` or the shorter suffix first); child table round trip; `ISA` inverse of `SA`; `RMQ` (kind 9, the persisted LCP pyramid of ADR-005 section 3.3): every entry of every level recomputed from the verified `LCP` array and the level below and compared (S2.5c; the `Sections` level checks the entry of the table, not the values); TEXT codec 4: every symbol below `SIGMA`; `COUNTS` equal to a recount of the text |

Access modes: `Checked` (default) clamps/validates every index read from `SA`, `ISA`, `CHILD`, `LCP_OVERFLOW` against its section bounds before use (a corrupt body then throws `InvalidDataException`, never reads outside the mapping); `Trusted` skips the checks and is opt-in for files the process wrote itself or verified at `Structure` level. This closes the weakness recorded in the K0 gaps for v6 ("query hot loops read raw pointers with Debug.Assert-only bounds ... Load validates header only"). Throughput gates in [PROGRESS-S1.md](../PROGRESS-S1.md) are measured in the default mode and `Trusted` is reported next to it (the overhead of `Checked` is UNVERIFIED).

`SuffixTreeSerializer.CalculateLogicalHash` accepts any `ISuffixTree` (`SuffixTreeSerializer.cs:30-47`); it must give the same value for an ESA and for the Ukkonen tree of the same text when requirement R-HASH of [ADR-001](ADR-001-index-contract.md) section 4 holds. `TEXT_SHA256` is the hash of the text alone and is a different value.

Writer atomicity: sections are streamed to `<path>.tmp` with the first 8 bytes zero; after all sections, the header (with CRCs) is written, the file is flushed, the magic is written **last**, then the file is renamed over `<path>`. A crash leaves either no file or a file without magic, which the dispatcher rejects as "unknown index kind". The writer builds sections directly from the build buffers ([ADR-002](ADR-002-sa-construction.md) section 3); no second in-memory copy.

## 7. Versioning and compatibility

* `VERSION_MAJOR` changes only for incompatible changes to the header or to the meaning of existing kinds; a reader refuses a larger major (`NotSupportedException` with both versions).
* `VERSION_MINOR` changes for additive features: new optional section kinds, new codecs of optional sections, new header bits in reserved space. A reader of the same major opens any minor and ignores unknown **non-required** sections; unknown **required** sections or unknown codecs of required sections are refused.
* The header page is 4096 bytes so up to 62 sections fit without moving anything.
* Endianness: little-endian only. A big-endian host throws `NotSupportedException` at open (zero-copy mapping cannot byte-swap). The v6 code makes the same assumption implicitly through raw pointer reads (`PersistentSuffixTreeNavigator.cs:139-140`, UNVERIFIED for big-endian hosts).

## 8. Load dispatch and relation to v6

New entry point, additive, outside the v6 classes: `SuffixIndexFactory.Open(string path, EsaOpenOptions? options = null)` (final name in WP 1b.7).
1. Read the first 8 bytes with `RandomAccess.Read` (no mapping yet).
2. If they equal the v6 magic bytes (the `int64` `0x5452454558494646` stored by the v6 writer) -> `PersistentSuffixTreeFactory.LoadPersistent(path)` (`PersistentSuffixTreeFactory.cs:130-146`, unchanged). Returns `PersistentSuffixTree` as `ISuffixTree`.
3. If they equal the SESA magic -> map the file, validate at the requested level, return `EsaSuffixTree`.
4. Otherwise -> `InvalidDataException("unknown suffix index kind")`.

Relation to v6, all of it tested (WP 1b.7):
* `PersistentSuffixTreeFactory.Load(esaFile)` keeps throwing its existing `InvalidOperationException("... Magic number mismatch.")` (`PersistentStorageHeaderValidation.cs:117-118`); the test pins this so nobody "fixes" the v6 loader by accident. `SuffixIndexFactory.Open(v6File)` returns the v6 tree. Existing v6 tests are unchanged and green.
* v6 stays the format of the online Ukkonen builder (and of S6 online append); SESA is the format of every static engine. No binary conversion exists or is planned: to convert, build an ESA from the v6 tree's text (`ISuffixTreeSearch.Text`) in seconds instead of the 14.9 s Ukkonen build (`BENCHMARK.md:22`).
* The logical export format v2 (`SuffixTreeSerializer`, text + hash) remains the portable exchange format for both; `Import` rebuilds with Ukkonen.
* v6 and SESA can be opened side by side in one process and queried through the same `ISuffixTree`, which is what the differential fuzz harness does.

## 9. Mapping and lifetime

`MemoryMappedFile.CreateFromFile(path, FileMode.Open, null, 0, MemoryMappedFileAccess.Read)`; one view of the whole file acquired with `SafeMemoryMappedViewHandle.AcquirePointer` and released in `Dispose`; sections are exposed as typed views over that pointer. All accessors check `ObjectDisposedException` at the public boundary only (not per element). Files larger than the address space are an S2 topic (out-of-core is untested in v6 as well, `BENCHMARK.md:188`). OS read-ahead is left to the platform: cold behaviour (first 100,000 queries after a cold load: 0.488 s vs 0.346 s warm for v6, `BENCHMARK.md:179`) is measured in WP 1b.9 and a managed pre-touch of sections (sequential read of the mapping) is the only warm-up allowed.

## 10. Risks and open points

* The `CHILD` bit packing is not designed here (P3). The container only fixes the section and the codec id.
* Whether `Checked` access costs more than a few percent is UNVERIFIED; if it does, the default stays `Checked` and the gate is reported in both modes.
* `LRS_RANK` / `NODE_COUNT` depend on the child-table pass; the writer computes them while building the table.
* Decision for the owner: extension and kind name (`.sesa`, "SESA"); 4096-byte header page versus a 256-byte header (the page costs 4 KiB, irrelevant above 1 MB).
