# S3.1 DEFINITIONS: the oracles of stage S3, by definition

Work package S3.1 of [PROGRESS-S3.md](../../../PROGRESS-S3.md). Design: [ADR-006](../../../adr/ADR-006-both-strands-ms-seeds-collections-batch.md) (sections 2.3, 3, 4, 6 and 15 are what is defined here). The code is `tests/SuffixTree/SuffixTree.Esa.Tests/S3/` (classes `*ByDefinition`; each class header carries the same text as the section below). Every definition is brute force, simple and obviously correct, and has at least one second computation that shares no code with it and none with the ESA or the Ukkonen tree (the twins, section 8). The golden vectors (section 9) are the expected output of these definitions: a second implementer (any language) reproduces them from this text alone.

## 0. Conventions

- A string is a sequence of letters (UTF-16 code units; every vector is ASCII). Letters are compared by ordinal value; **nothing is case-folded**. Positions are 0-based; an interval `[s, e)` is half-open; `T[a..b)` is the substring from `a` to `b - 1`.
- `T` is the **text** (length `n`), `P` a **pattern** (length `m`), `Q` a **query** (length `L`). `rc(x)` is the reverse complement (section 3). `occ(T, x)` is the list of start positions `r` (0 <= r <= n - |x|) with `T[r..r+|x|) = x`, **ascending, overlapping occurrences included**. The empty string occurs at every position `0 .. n - 1` (the library convention: `LongCount` of the empty pattern is `n`).
- A **list is ascending** unless the text says another order. "Sorted ordinal" means by `string.CompareOrdinal` (a prefix sorts before its extensions).
- A **refusal** is an `ArgumentException` (or `ArgumentOutOfRangeException` for a number out of range) whose message **names** what is refused (the letter and its code, the document and the offset, the separator). The vectors record a refusal as `"error": <name>` plus the named values; the message text is not part of a vector.

## 1. Matching statistics (D1)

**Input:** a text `T` (n >= 0) and a query `Q` (L >= 0), both arbitrary strings.
**Output:** three parallel arrays of length `L` (nothing for the empty query), for `i = 0 .. L - 1`:

- `ms[i]` = the largest `l` with `0 <= l <= L - i` such that `Q[i..i+l)` occurs in `T`. `l = 0` always qualifies (also when `T` is empty), so `ms[i] = 0` exactly when the letter `Q[i]` does not occur in `T`.
- `count[i]` = `|occ(T, Q[i..i+ms[i]))|` when `ms[i] >= 1`; **`count[i] = 0` when `ms[i] = 0`** (the oracle does not say "n + 1 occurrences of the empty string"; S3.4 maps its interval of the empty match to this).
- `positions[i]` = `occ(T, Q[i..i+ms[i]))` when `ms[i] >= 1`, the empty list when `ms[i] = 0`.

`ms[i] <= min(L - i, n)`; a query longer than the text is allowed. **Tie rules:** none are needed (the value is a maximum, the list is the full occurrence list). **The brute force:** for each `i`, for each `r`, the length of the common prefix of `Q[i..]` and `T[r..]`; `ms[i]` is the largest of them, `count[i]` the number of `r` that reach it.
**Worked examples.** `T = banana`, `Q = bandana`: `ms = [3,2,1,0,3,2,1]`, `count = [1,2,2,0,2,2,3]`, `positions = [[0],[1,3],[2,4],[],[1,3],[2,4],[1,3,5]]`. `T = ab`, `Q = ababab` (a query longer than the text): `ms = [2,1,2,1,2,1]`. `T = banana`, `Q = ""` (the empty query): all three arrays are empty. `T = ""`, `Q = abc`: `ms = [0,0,0]`, `count = [0,0,0]`.

## 2. SMEM (D2), a minimum length

**Input:** `T`, `Q`, `minLength >= 1` (a smaller value is refused). **Output:** the list of **supermaximal exact matches** as query intervals `(start, length)` sorted by `start` (two SMEMs never share a start). Each SMEM also has `count` and `positions` = `|occ(T, Q[start..start+length))|` and the list itself (this is the seed output of S3.5). Three definitions, implemented separately, all giving the same set (ADR-006 section 4, M6; the commutation with the minimum length is the same statement for each):

- **(i) Li's definition over all occurring query intervals.** `F = { (i, j) : 0 <= i < j <= L, Q[i..j) occurs in T }`. `(i, j)` in `F` is **supermaximal** when no other member `(i', j')` of `F` has `i' <= i` and `j <= j'`. SMEM = the supermaximal members with `j - i >= minLength`.
- **(ii) The rule on ms[].** With `ms` of section 1: `(i, i + ms[i])` is an SMEM when `ms[i] >= max(1, minLength)` and `i + ms[i] > (i - 1) + ms[i - 1]` (for `i = 0` the right end of "i - 1" is taken as 0).
- **(iii) MEM containment.** The MEM list of the existing definition-level code `SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(T, Q, 1)` (every `(r, q, len)` that is left- and right-maximal) gives the query intervals `(q, q + len)`; SMEM = those distinct intervals that **no other MEM interval strictly contains**, with `len >= minLength`.

**Edge cases.** The empty query and an empty text give the empty list; a letter of `Q` that is not in `T` ends every interval that would pass through it.
**Worked examples.** `T = banana`, `Q = bandana`, `minLength = 1`: SMEMs `(0,3,count 1,[0])` ("ban") and `(4,3,count 2,[1,3])` ("ana"). `T = abcdxbcx`, `Q = abcd`: the MEM list is `(0,0,4)` and `(5,1,2)` ("bc": left- and right-maximal, but its query interval `[1,3)` lies inside `[0,4)` which occurs) so the SMEM list is `[(0,4)]` only.

## 3. Both strands (D3)

**Alphabets.** `Dna` = the letters `A C G T R Y K M B V D H S W N` with the complement pairs `A-T`, `C-G`, `R-Y`, `K-M`, `B-V`, `D-H` and the self-complementary `S`, `W`, `N`. `Rna` = the same with `U` in place of `T`: `A-U`, `C-G`, `R-Y`, `K-M`, `B-V`, `D-H`, `S`, `W`, `N`. **Upper case only: `a` has no complement. `T` has no complement in `Rna`, `U` none in `Dna`, `#` none in either.** N and the IUPAC letters are **ordinary letters**: `N` matches only an `N` of the text, `R` only an `R` (a degenerate match is stage S4's); their complements exist because a reverse complement must be total over the alphabet. (The table is the definition; the twin derives it from the meaning of the IUPAC letters: each letter is a set of bases, the complement of a letter is the letter whose set is the complement of every base of the set.)

**Reverse complement.** `rc(x)` = the letters of `x` in reverse order, each replaced by its complement. A letter without a complement is **refused by name**: the first such letter by index, scanning `x` from index 0, with its index (the message names the letter, its code and the alphabet). `rc("") = ""`; `rc(rc(x)) = x`.

**Hits of a pattern `P` (length `m`) in `T` (length `n`) on a strand.**

- **Forward:** one hit `(Forward, textStart = p, length = m, strandStart = p)` for every `p` in `occ(T, P)`.
- **Reverse:** one hit `(Reverse, textStart = p, length = m, strandStart = n - (p + m))` for every `p` in `occ(T, rc(P))`. The **text interval** is `[p, p + m)` on the forward strand, so a hit is always comparable with the text; `strandStart` is the position of `P` on the reverse strand read 5' to 3' (`P = rc(T)[strandStart .. strandStart + m)`).
- **Both:** all forward hits (ascending `textStart`), then all reverse hits (ascending `textStart`).
- **Count** = the number of hits of the mode. **`count(Both, P) = count(Forward, P) + count(Forward, rc(P))`, always.** **A pattern that is its own reverse complement (`P = rc(P)`) is counted twice** in `Both`: every occurrence is a forward hit and a reverse hit at the same text interval (what `mummer -b` reports; no tie rule).
- **The empty pattern** has `n` forward hits (`p = 0 .. n - 1`, strand start `p`), `n` reverse hits (`p = 0 .. n - 1`, strand start `n - p`) and `2n` in `Both` (`rc("") = ""`); this is a convention, not a derived fact: a scan of `rc(T)` would put the reverse hits at `1 .. n`, so the twin treats the empty pattern as this special case.
- **The complement is needed only for `Reverse` and `Both`**: in `Forward` mode a pattern with a letter that has no complement is searched as it is. In `Reverse` and `Both` it is refused by name (before any hit is computed).
- **The twin** scans `rc(T)` for `P`: a hit at `s` in `rc(T)` is the reverse hit at `p = n - (s + m)`, `strandStart = s`.

**The matches of a query `Q` (length `L`) on the strands.** For a minimum length `minLength >= 1`: the **forward** matches are the MEMs (or MUMs) of `(T, Q)`; the **reverse** matches are the MEMs (or MUMs) of `(T, rc(Q))`. A MEM is `(textStart r, queryStart q, length len)` with `len >= minLength`, `T[r..r+len) = Q[q..q+len)`, and left- and right-maximal (the existing `FindMaximalExactMatchesByDefinition`); a MUM is a MEM whose string occurs once in `T` and, for `MumUniqueness.Both`, once in the query **of the strand searched** (`rc(Q)` for the reverse strand; occurrences may overlap); for `MumUniqueness.Reference` once in `T` only (the existing `FindMaximalUniqueMatchesByDefinition`). A reverse match is reported with `queryStart = q'` **on the strand searched** (the reverse complement, as `mummer` without `-c` does) and the **forward query coordinate** `forwardQueryStart = L - (q' + len)`; its `textStart` is the position on the forward text. Order within a strand: ascending `queryStart` (of the strand searched), then ascending `textStart` (the order of the existing code). `Both` = the forward list, then the reverse list. A letter of `Q` without a complement is refused by name in `Reverse` and `Both`.
**The twin** is an independent implementation (maximal runs on the diagonals) over `(rc(T), Q)`: the match `(r, q', len)` of `(T, rc(Q))` is the match `(n - (r + len), L - (q' + len), len)` of `(rc(T), Q)`.

**Worked examples.** `Dna`, `T = GAATTCAGAATTC` (n = 13), `P = GAATTC` (a palindrome): forward `[0, 7]`, reverse text starts `[0, 7]` with strand starts `[7, 0]`, `count(Both) = 4`. `T = AACGTT`, `P = ACG`: forward `[1]`; `rc(P) = CGT` occurs at 2, so reverse text start `[2]`, strand start `6 - (2 + 3) = 1`; `count(Both) = 2`. `rc(ACGTRYKMBVDHSWN) = NWSDHBVKMRYACGT`. `T = TTTACGT`, `Q = ACGAAA`, `minLength = 3`: forward MEMs `[(3,0,3)]`; `rc(Q) = TTTCGT`, reverse MEMs `[(0,0,3, forwardQueryStart 3), (4,3,3, forwardQueryStart 0)]`.

## 4. Collections (D4)

**Documents.** A collection is a list of `r >= 0` documents `d_0 .. d_{r-1}` (strings, **empty documents allowed**). It is laid out in one of two forms:

- **separated:** one separator letter `s` (a parameter, default `#`) **between** the documents: `Text = d_0 s d_1 s ... s d_{r-1}` (`r - 1` separators; `r = 0` gives the empty text). `Starts[k] = sum_{j<k} (|d_j| + 1)`.
- **separator-free (the legacy form):** `Text = d_0 d_1 ... d_{r-1}`. `Starts[k] = sum_{j<k} |d_j|`.

`Lengths[k] = |d_k|`. A document that contains the separator letter is **refused by name** (the document and the offset of its first separator letter). A document may contain any other letter.

**Position to document.** `DocumentOf(p)`, for `0 <= p < |Text|`: the unique `k` with `Starts[k] <= p < Starts[k] + Lengths[k]`, and `offset = p - Starts[k]`. **A separator position has none** (and an empty document owns no position). A position outside `[0, |Text|)` is refused (`ArgumentOutOfRangeException`). The twin is a binary search over `Starts`. **Document to position:** `PositionOf(k, o) = Starts[k] + o` for `0 <= k < r` and `0 <= o < Lengths[k]` (a letter of the document; an `o` equal to the length is the separator or the end, and is refused). `PositionOf(DocumentOf(p)) = p` for every position that has a document.

**Occurrences per document.** For a non-empty pattern `P` (an empty pattern is refused by name in every collection operation): the hits are computed **per document**, so none crosses a border. Mode `Forward`: `(document k, offset o, strand Forward, strandOffset o)` for `o` in `occ(d_k, P)`. Mode `Reverse`: `o` in `occ(d_k, rc(P))`, `strandOffset = Lengths[k] - (o + m)`. `Both`: the forward hits, then the reverse hits; each group sorted by `(document, offset)`. **A pattern that contains the separator letter is refused by name** (separated form), before the complement is looked at. The twin scans the separated text and maps each position by `DocumentOf`.
**Listing and counting.** `ListDocuments(P, mode)` = the distinct documents of the hits, ascending; `CountDocuments(P, mode)` = their number. The definition collects a set; the twin marks a stamp array.
**The border filter (legacy form).** In the separator-free text, the occurrences of `P` are all `p` in `occ(Text, P)` (a hit may cross a border). **The filter keeps `p` when `DocumentOf(p) = (k, o)` and `o + m <= Lengths[k]`** (the occurrence lies inside one document). `count` = the number kept, `locate` = the kept positions with their `(document, offset)`. The twin scans each document separately and maps the offsets to positions.
**k-common substrings.** For `k = r >= 1` documents and `q = 1 .. k`: `l(q)` = the largest length of a **non-empty** string that is a substring of at least `q` distinct documents (`0` when there is none, e.g. all documents empty), and `S(q)` = the set of **all distinct** strings of length `l(q)` that are substrings of at least `q` documents, **sorted ordinal** (empty when `l(q) = 0`). `l` is non-increasing in `q`; `l(1)` is the longest document and `S(1)` the distinct longest documents. (The existing `SuffixTreeAlgorithms.FindLongestCommonSubstrings` / `LongestCommonSubstringLengthsBySupport` are the differential for collections of at most 60,000 documents.) The twin walks by length: for each length the dictionary from the substrings of that length to the number of documents that hold them.

**Worked examples.** Documents `["ab", "", "c", "bab"]`, separator `#`: `Text = ab##c#bab`, `Starts = [0,3,4,6]`, `Lengths = [2,0,1,3]`, `DocumentOf` of positions 0 .. 8 = `(0,0) (0,1) none none (2,0) none (3,0) (3,1) (3,2)` (position 3 is a separator, and the empty document 1 starts there). Separator-free: `Text = abcbab`, `Starts = [0,2,2,3]`, positions 0 .. 5 = `(0,0) (0,1) (2,0) (3,0) (3,1) (3,2)`. Pattern `b`: forward hits `(0,1) (3,0) (3,2)`, listing `[0,3]`, count 2; pattern `ab`: `(0,0) (3,1)`. Border filter on the separator-free text `abcbab`: `bc` (at 1) crosses the border of documents 0 and 2 and is dropped (count 0); `b` keeps all three occurrences; `ab` (at 0 and 4) keeps both. k-common of `["abcd","bcde","cdef"]`: `l = [4,3,2]`, `S(1) = {abcd, bcde, cdef}`, `S(2) = {bcd, cde}`, `S(3) = {cd}`. A pattern `b#c` over `["ab","cd"]` is refused (names `#`).

## 5. The mgaps side (D5)

There is **no clustering oracle**: the recorded outputs of the real MUMmer 3.23 are the oracle and the clusterer is S3.9. This package delivers the **loaders** and the **parsed types**. The four recorded corpora are read in place (`tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/mummer_suite_{mgaps,nucopts,tools,dnadiff}_real_oracle.jsonl.gz`, one JSON object per line, produced by `tools/review/oracles/B10/mummer_suite_real_oracle.py`). A row of the **mgaps** corpus has `refs` and `qrys` (lists of `[name, sequence]`, one each), `mode` (`-mum`, `-mumreference` or `-maxmatch`), `args` (`l` minimum match length, `c` minimum cluster length, `s` maximum gap, `d` diagonal difference, `f` diagonal factor), `mummer` and `mgaps` (the two recorded texts). Counts: 200 rows (70 `-maxmatch`, 66 `-mumreference`, 64 `-mum`), 2,030 forward-strand and 1,055 reverse-strand matches, 140 rows with reverse-strand matches. The other corpora hold `refs`, `qrys`, `options` and `delta` (nucopts 60 rows, tools 40 rows with `coords`, `snps`, `aligns`, `filters`, dnadiff 50 rows with `files`, `rc`, `err`).

- **`mummer` text:** `> name` opens the forward section, `> name Reverse` the reverse-strand section; each other line is `ref query len` (three integers, **1-based**; in the reverse section `query` is the position on the **reverse complement** of the query). A section may be empty. The set of matches of a section is compared as a set (the file lists them in reference order, the definitions in query order).
- **`mgaps` text:** the same headers; a line is `ref query len overlap refGap queryGap` with `overlap` = `none` or a negative integer (the overlap with the previous match of the cluster that mgaps cut off; **the match shown is already trimmed**: it is a sub-interval, on the same diagonal, of a recorded `mummer` match), `refGap` and `queryGap` = the distances from the end of the previous match of the cluster to the start of this one, or `-` for the first match of a cluster. **A line that starts with `#` ends a cluster.**
- **A cluster** is parsed to its matches (as recorded) and its **extent**, as the repository's own replay test computes it: `refStart = min(ref) - 1`, `refEnd = max(ref + len - 1) - 1`, `queryStart = min(query) - 1`, `queryEnd = max(query + len - 1) - 1` (0-based, ends inclusive); for a reverse cluster the query extent is mapped to the forward strand of a query of length `L`: `(queryStart, queryEnd) = (L - 1 - queryEnd, L - 1 - queryStart)`.
- **Reproduction by definition:** the forward set of a row is `{(r + 1, q + 1, len)}` of the MEM / MUM definition of section 3 over `(reference, query)`, the reverse set the same over `(reference, rc(query))` (modes: `-maxmatch` MEM; `-mum` MUM with `Both`; `-mumreference` MUM with `Reference`; minimum length `l`).

## 6. The seven edge cases (R13)

| edge case | where | rule | worked example |
|---|---|---|---|
| the empty query | sections 1, 2, 3 | all result lists are empty | `ms(banana, "") = []` |
| a query longer than the text | section 1 | allowed; `ms[i] <= n` | `ms(ab, ababab) = [2,1,2,1,2,1]` |
| `ms[i] = 0` | section 1 | `Length = 0`, `Count = 0`, no positions | `ms(banana, bandana)[3] = 0`, `count = 0` |
| a letter without a complement | section 3 | refused by name in `Reverse` and `Both`; `Forward` does not need it | `rc("ACX")` names `X`; `Dna` has no `a`, no `U` |
| the separator letter in a pattern | section 4 | refused by name (collection operations) | `b#c` over `["ab","cd"]` names `#` |
| a pattern that is its own reverse complement | section 3 | counted twice in `Both` | `GAATTC` in `GAATTCAGAATTC`: forward 2, reverse 2, both 4 |
| N and the IUPAC letters as ordinary letters | section 3 | no wildcard; the complement table exists | `N` in `ACNGT`: forward 1, reverse 1 (self-complementary), `R` in `AG`: 0 |

## 7. Orders and ties, in one place

ms and the occurrence lists: ascending positions. SMEM: ascending `start`. Strand hits: forward list, then reverse list, each ascending by text start. Query matches: per strand ascending `(queryStart, textStart)`, forward before reverse. Collection hits: forward group then reverse group, each by `(document, offset)`. Listing: ascending documents. k-common substrings: sorted ordinal. No definition has a tie that needs a rule beyond these.

## 8. The twins (each shares no code with its definition, with the ESA or with the Ukkonen tree)

| definition | twin |
|---|---|
| D1 ms[], counts, positions | a suffix automaton of `rev(T)` walked by `rev(Q)`; counts and end positions by the suffix-link tree |
| D2 SMEM | the three definitions of section 2 against each other (the rule on the ms[] of the brute force and on the automaton's) |
| D3a complement table, rc | the table derived from the base sets of the IUPAC letters; rc by a separate loop |
| D3b strand count / locate / coordinates | a scan of `rc(T)` for `P` against a scan of `rc(P)` in `T` |
| D3c strand matches of a query | the diagonal-run implementation over `(rc(T), Q)` mapped back |
| D4a layout, `DocumentOf`, `PositionOf` | a binary search against the linear scan; the layout split back at the separator |
| D4b per-document hits, listing, counting | a scan of the separated text mapped by `DocumentOf`; a stamp array against a set |
| D4c border filter | the scan of each document, offsets mapped to positions |
| D4d k-common | a by-length traversal against the all-substrings brute force; `FindLongestCommonSubstrings` as a differential |
| D5 mgaps / mummer text | a second parser (a pattern match against the line split) and the diagonal consistency of the clusters |

## 9. The golden vectors (`vectors/*.jsonl`)

Plain JSON, one object per line, `\n` line ends, no BOM, ASCII only (a quote, a backslash and a control character are escaped, anything above 126 as `\uXXXX`), keys in the order written below, integers in decimal, no spaces. The C# test `S3VectorTests` regenerates every file from the definitions and the generators (pinned seed `0x53335F31`) and compares the bytes; the files are at most 400,000 bytes in all. Every file's first record is `{"id":"format","file":"<name>","version":1,"definition":"<id>"}`.

| file | record fields (after `id`) |
|---|---|
| `ms.jsonl` | `text`, `query`, `ms` (ints), `count` (ints), `positions` (list of lists) |
| `smem.jsonl` | `text`, `query`, `min`, `smem` = list of `[start, length, count, [positions]]` |
| `complement.jsonl` | the two table records `{"id":"table-dna","alphabet":"dna","complement":{"A":"T",...}}` (keys sorted ordinal; every letter that has a complement); then `alphabet` (`dna`/`rna`), `string`, and either `rc` or `error` = `no_complement` with `letter` and `index` |
| `strand.jsonl` | `alphabet`, `text`, `pattern`, `forward` (text starts), `reverse` (text starts), `reverse_strand` (the strand starts, same order), `count` = `{"forward":a,"reverse":b,"both":c}`, `palindrome` (bool); when the pattern has a letter without a complement, `forward` (valid) and `error` / `letter` / `index` replace the reverse fields |
| `strand_matches.jsonl` | `alphabet`, `text`, `query`, `min`, `mem` / `mum_both` / `mum_reference`, each `{"forward":[[r,q,len]..],"reverse":[[r,q',len,forwardQueryStart]..]}`; a query with a letter without a complement has `error` / `letter` / `index` instead |
| `collection_map.jsonl` | `separator` (a one-letter string or null), `documents`, `text`, `starts`, `lengths`, `document_of` (per position: null or `[document, offset]`); a document holding the separator: `error` = `separator_in_document`, `document`, `offset` |
| `collection_hits.jsonl` | `documents`, `pattern`, `forward` (`[document, offset]`), `reverse` (`[document, offset, strandOffset]`), `listing` = `{"forward":[..],"reverse":[..],"both":[..]}`, `count_documents` likewise; or `error` = `separator_in_pattern` / `empty_pattern` / `no_complement` |
| `collection_border.jsonl` | `documents`, `text` (separator-free), `starts`, `lengths`, `patterns` = list of `{"pattern":P,"unfiltered":[positions],"count":c,"locate":[positions],"hits":[[document,offset]..]}` |
| `collection_kcommon.jsonl` | `documents`, `lengths` (`l(1) .. l(k)`), `substrings` (`S(1) .. S(k)`, each a sorted list) |
