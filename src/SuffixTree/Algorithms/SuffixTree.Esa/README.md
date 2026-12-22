# SuffixTree.Esa

An enhanced-suffix-array (ESA) backend for the suffix-tree API of this repository, for .NET 10. The index is a suffix array, its LCP array and a child table over
the text; it is node for node the terminated suffix tree of the Ukkonen implementation (same node counts, same `Traverse` event stream, same logical hash,
checked by the tests), so every `ISuffixTree` consumer works unchanged. It adds a 64-bit navigation and suffix-array surface (`ISuffixIndex`,
`ISuffixTreeNavigation`, `ISuffixArrayAccess`), and a persistent container, **SESA**, that is built by an external-memory pipeline with bounded RAM and read in
place through a memory mapping.

**Status.** Stage S1 of the suffix-tree upgrade (`docs/refactoring/suffix-tree-upgrade/`), measured and reviewed, not yet released as a package: no `PackageId`, no tag.
**`EsaIndexBuilder.Build` builds a container** (section "Building a container"). Everything below is x86-64 Linux, .NET 10 unless it says otherwise.

**When to reach for it.** The in-memory `SuffixTree` (Ukkonen) takes about 169 bytes per character and 14.6 s for 10 Mbp of DNA; `SuffixTree.Persistent` (v6) takes 14.9 s and 56 bytes per
character on disk. The ESA takes 10 bytes per character (plus the 2-byte-per-character string it shares with the caller) and about one second per 10 Mbp in memory, answers counts and locates
within 1.15x of the fastest tools measured (count 647k against 747k per second, locate 990k against 1.14M patterns per second), and as a container is opened in milliseconds and read from disk with no managed heap. Use the Ukkonen tree when the text must grow online, or the text is a few
kilobytes and nothing else matters. Use `SuffixTree.Persistent` when your program must build a file through the public API today. Use the ESA for everything that is built once and queried a lot,
for texts that do not fit the heap (build the container offline), and for code that wants the navigation API.

| | `SuffixTree` (Ukkonen, in memory) | `SuffixTree.Persistent` (v6, mmap) | `SuffixTree.Esa` in memory | `SuffixTree.Esa` container (SESA, mmap) |
|---|---|---|---|---|
| build 10 Mbp random DNA, 1 thread | 14.6 s | 14.9 s | **1.138 s** [1.118-1.174] (public `CreateEsa` 0.841 s [0.832-0.907]) | 2.33 s [2.04-2.39] at 10^7, 4 threads; 17.9 s [15.9-19.4] at 10^8, 4 threads |
| size per character | 169 B (+2 B text) | 56.2 B (file) | **10.00 B** (+2 B for the caller's string it shares) | 9.25 B (core) / 13.25 B (with the Psi section) on disk |
| peak memory of the build | 1,761 MB | 1,179 MB (46 MB anonymous) | 153.8 MB (15.4 B/char) | RssAnon 253 MB [247-256] at 10^8 (286 MB on genome-like text; gate 320 MB) in S1; since S2.14b 153 MB at 10^8, 159 MB at 5x10^8, 158 MB at 10^9 and 162 MB at 1.5x10^9 (measured: flat above 5x10^8; the blocks that a phase frees are returned to the system, the write buffers of PH3 are reused, the managed garbage is bounded: see PROGRESS-S2.md) |
| count of 20-mers, 1 thread | 589,810 /s | 388,371 /s | 647,176 /s [611,792-824,474] | 1.00-1.03 of the in-memory tree on DNA, 4 threads (0.93 on a 20-letter text) |
| locate of 1,000 8-mers | 49,653 patterns/s | 39,943 patterns/s | 990,228 patterns/s [876,565-1,627,933] (`FindAllOccurrences`); 2,173,239 /s with the lazy `Locate` | as in memory |
| alphabet | UTF-16 | UTF-16 (ASCII stored in 1 B) | UTF-16 | **bytes only (0-255)** |
| longest text | 1,073,741,823 | 1,073,741,823 | 1,073,741,823 (a `string` cannot be longer) | 2,147,483,590 through `Open` (the 32-bit `ISuffixTree` surface); 4,294,967,292 through `OpenIndex` (the long surface, 4-byte positions; 5-byte positions are stage S2.7). See the table of limits |

Sources: the Ukkonen and v6 columns are `docs/refactoring/suffix-tree-upgrade/BENCHMARK.md` section 1 (2026-11-03); the ESA columns are the gate tables of ADR-004 section 5a "1b.9" (A1, A2, A3, A4, A6, C),
rows `analysis/bench/results_1b9_rows.tsv` (lines 9, 12, 22, 44, 202, 205, 206) and `results_1b9_chain.txt`; five fresh processes per row, median [min-max], 4 vCPU Intel Xeon under KVM, 15 GB. The machine
has two timing states (1.2-1.4x between groups of fresh processes), so read a ratio of less than 1.4 between two rows of different days as "the same". 10 Mbp is `dna_10m` of `analysis/bench`.

---

## Features

| Feature | Details |
|---|---|
| **`ISuffixTree` unchanged** | `Contains`, `FindAllOccurrences`, `CountOccurrences`, `LongestRepeatedSubstring`, distinct substrings, longest common substring, exact-match anchors, maximal exact / unique matches, maximal repeated pairs, `Traverse`, `PrintTree`; identical answers to the Ukkonen tree (a differential fuzz of 111,227 cases in 10 minutes, 0 failures). |
| **Long navigation surface** | `IndexLocus` (a suffix-array interval and a depth), `TryExtendRight` / `TryExtendLeft`, lazy paged `Locate`, `TryParent`, `TryChild`, `GetChildren`, `TrySuffixLink`, `EdgeSymbol`, `SuffixAt`, `RankOf`, `LcpAt`, `Lcp`, `Lca`. `Support(IndexOperation)` says which operations are native and which build something first. |
| **Long search surface** | `ISuffixIndexSearch`: `LongCount`, `TryFind`, paged `Locate` and the lazy `EnumerateOccurrences` of a pattern at 64 bits; `SuffixIndexFactory.OpenIndex` opens a container of any size the reader holds, above 2^31 symbols too. The `int` API (`ISuffixTree`) is unchanged. |
| **64-bit traversal** | `EsaSuffixTree.TraverseLong(ISuffixTreeLongVisitor)` walks the whole tree in one call with a visitor whose node and leaf numbers are `long` (the events, their order and their fields are those of `Traverse`), for a container of any size that `SuffixIndexFactory.OpenIndex` opens; the 32-bit `Traverse` is unchanged and still refuses a text above 2^31 symbols by name. It holds no table of n entries (the 32-bit walk holds 4 bytes a symbol and n / 8 bytes): a stack of at most the height of the tree (56-byte frames, 2^24 at most; `a^n` and `(ab)^m` hold one or two), the pages of the container and a few counters. A damaged child table, LCP array or suffix array is `InvalidDataException`; a suffix array that names a position twice is found at the end of the walk. |
| **Container (SESA)** | One file, memory-mapped read-only, read in place; CRC-32C per section; three validation levels; `Checked` / `Trusted` access; deterministic bytes. |
| **Concurrent readers** | Any number of threads over one tree; `Dispose` while calls are in flight is safe (section "Threads and disposal"). |
| **Managed code only** | `SuffixTree.Esa` has no native binaries and no P/Invoke of its own. (The v6 loader that `SuffixIndexFactory.Open` can dispatch to, in the referenced `SuffixTree.Persistent`, has advisory `posix_madvise` / `PrefetchVirtualMemory` imports that a SESA file never reaches.) `IsAotCompatible` and `IsTrimmable` are set; a console program that builds an in-memory tree, opens a container at the `Structure` level, walks to a parent and calls the dispatcher published with `PublishAot` (linux-x64) without a trim or AOT warning and ran correctly (speed not measured). |

---

## Quick start

All samples below were compiled and run against this repository (see the footer), in a console project with implicit usings and `using SuffixTree; using SuffixTree.Esa; using SuffixTree.Indexing; using System.Text;`.

### An in-memory index of a string

```csharp
using EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa("abracadabra");   // the tree shares the string, it does not copy it

tree.Contains("bra");                                   // true
tree.CountOccurrences("a");                             // 5
int[] where = tree.FindAllOccurrences("abra").Order().ToArray();   // [0, 7]: the library returns suffix-array order, sort if you need ascending
tree.LongestRepeatedSubstring();                        // "abra"
```

`EsaSuffixTreeFactory.Create(string)` returns the same tree typed as `ISuffixTree`, which is not `IDisposable`: use `CreateEsa` (or cast) to write `using`.

### A text that is not a string: the packed text

```csharp
using PackedDnaText text = PackedDnaText.Pack("ACGTNACGT".AsSpan());          // 3 bits per symbol: A, C, G, N, T are five letters; a text of ACGT alone takes 2 bits, a quarter of a byte per symbol
using EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(text);               // SA 4 + LCP 1 + CHILD 4 + the text 0.25 = 9.25 bytes per symbol; no string, no one-byte-per-symbol copy
text.Dispose();                                                                // the tree holds a share of the memory of its own: it goes when the tree is disposed

using PackedDnaText made = PackedDnaText.Create(5_000_000L, (chunk, start) =>        // a text made chunk by chunk, never a string: Create goes beyond the 1,073,741,791 symbols that a string can hold
{
    for (int i = 0; i < chunk.Length; i++) chunk[i] = "ACGT"[(int)(((start + i) * 2654435761L >> 13) & 3)];
});
using PackedDnaText ofFile = PackedDnaText.OpenContainer("genome.sesa");       // the TEXT section of a container, mapped read-only: nothing is copied
```

`PackedDnaText` holds at most `PackedDnaText.MaxLetters` = 8 distinct letters (the ACGT of a genome, N or the ambiguity codes as far as eight go) at `b = max(1, ceil(log2 sigma))` bits per symbol (the rule of the TEXT section of a container; one or two letters take one bit, three or four two, five to eight three) in native memory, in the layout of that section (a big-endian bit stream and 64 zero bytes of padding), so that a packed text and the TEXT section of a container of the same text are the same bytes. A ninth letter is an `ArgumentException` that names the reason; a protein goes through `Create(string)`. The tree answers as the tree of the same letters as a string, node for node; its limit is `IndexLimits.MaxInMemoryText` (the suffix array is one array). `Create` takes a generator because the alphabet is known only at the end: the text is packed at 3 bits as it comes and again at 2 (or 1) in the same memory when the end shows fewer letters.

### Walk the tree: extend a match, count it, page through its positions

```csharp
IndexLocus locus = tree.Root;
foreach (char c in "abr")
{
    // the result may be the same variable as the locus (see "Limits and guarantees", item 10); a failed call leaves the default locus in it
    if (!tree.TryExtendRight(locus, c, out locus)) { /* the string does not occur */ break; }
}
long count = tree.Count(locus);                          // 2 occurrences of "abr"
Span<long> page = stackalloc long[8];
int got = tree.Locate(locus, skip: 0, page);             // up to 8 positions; call again with skip += got for the next page (suffix-array order)

Span<IndexLocus> kids = stackalloc IndexLocus[8];
int kidCount = tree.GetChildren(tree.Root, kids);        // the terminator child ($, key -1) first, then ascending by first symbol
int first = tree.EdgeSymbol(kids[1], 0);                 // 'a'
tree.TryExtendRight(tree.Root, "abra".AsSpan(), out IndexLocus abra);
tree.IsExplicitNode(abra);                               // true: "abra" is followed by different symbols
tree.TrySuffixLink(abra, out IndexLocus link);           // the node of "bra"; the first call builds the navigation pack (about 0.1 s per 10 Mbp)
```

### Matching operations

```csharp
foreach (var m in tree.FindMaximalExactMatches("cadabrax", minLength: 4))
    Console.WriteLine($"text@{m.PositionInText} query@{m.PositionInQuery} length {m.Length}");   // "cadabra" and "abra"
string common = tree.LongestCommonSubstring("xcadabrax");      // "cadabra"
long distinct = tree.CountDistinctSubstrings();                 // 54
```

These need suffix links, so the first call builds the navigation pack (the inverse suffix array and an LCP pyramid, 4.13 B/char, once, thread-safe).

### Open a container

```csharp
using EsaSuffixTree file = EsaSuffixTreeFactory.Open("genome.sesa");        // Header level, Checked access: the defaults
Console.WriteLine($"{file.TextLength} symbols, {file.CountOccurrences("GATTACA")} x GATTACA");

using var strict = EsaSuffixTreeFactory.Open("genome.sesa",
    new EsaOpenOptions { Validation = EsaValidationLevel.Structure, VerifyTextSha256 = true,
                         WorkDirectory = "/scratch" });   // re-derive everything once; the scratch of a large text (12 bytes per symbol) goes to /scratch, default: the temporary directory

using var fast = EsaSuffixTreeFactory.Open("genome.sesa",
    new EsaOpenOptions { Validation = EsaValidationLevel.Sections, Access = EsaAccessMode.Trusted });

ISuffixTree any = SuffixIndexFactory.Open("genome.sesa");                  // a SESA container or a v6 persistent file, told apart by the magic
((IDisposable)any).Dispose();
```

`SuffixIndexFactory.Open` returns `ISuffixTree`, which is not `IDisposable`: cast to dispose it. A v6 file ignores the options.

### A container of any size: the long API

```csharp
using EsaSuffixTree big = SuffixIndexFactory.OpenIndex("genome.sesa");   // any container the reader holds, above 2^31 symbols too (Open refuses it above IndexLimits.MaxFacadeText)
long count = big.LongCount("GATTACA");                                    // a 64-bit count; the empty pattern counts the text length
Span<long> page = stackalloc long[16];
int got = big.Locate("GATTACA", skip: 0, page);                           // up to 16 positions in suffix-array order; add got to skip for the next page, a skip above 2^31 is fine
long[] firstThree = big.EnumerateOccurrences("GATTACA").Take(3).ToArray(); // lazy: the list of a pattern with 3 x 10^9 occurrences is never built
bool found = big.TryFind("GATTACA", out IndexLocus locus);                // the locus of the pattern: walk on with TryExtendRight, TryChild, TrySuffixLink
```

The 32-bit members of a tree that `OpenIndex` returned for a text above `IndexLimits.MaxFacadeText` answer when the answer is a 32-bit number (`CountOccurrences("GATTACA")`, `Contains`, `Text[i]`) and throw `NotSupportedException` that names the 64-bit member when it is not (`NodeCount`, `FindAllOccurrences` of a frequent pattern, `LongestRepeatedSubstring` of a repeat that no string holds).

**The levels** (`EsaValidationLevel`, each includes the cheaper ones):

| level | what it checks | cost | what it does not catch |
|---|---|---|---|
| `Header` (default) | magic, version, endian probe, header CRC-32C, file size, every section inside the file, aligned, not overlapping, element counts and widths, the alphabet, the layout of the packed text | O(sections): 13-15 ms for the first `Open` of a fresh process (JIT), 7.4-8.6 ms with ReadyToRun, 13 us warm; 20 ms with a cold page cache | any damage to a section body |
| `Sections` | also the CRC-32C of every section payload and that every byte between the sections is zero | one sequential pass: 33 ms for the 132 MB container of 10 Mbp, about 0.6 s at 10^8 | a body that was damaged and then re-checksummed |
| `Structure` | also the arrays against each other and the text: the suffix array is a permutation and sorted, the LCP array and the child table equal the recomputed ones, the statistics, the Psi array, the symbol counts (and with `VerifyTextSha256` the text hash) | linear (S2.8): about 2 s at 10 Mbp, 19 - 23 s at 10^8 and 3 min at 5 x 10^8 with 4-byte positions (5-byte positions: 2.0 s at 10 Mbp and 25 s at 10^8) on the machine of the gates; S1 needed 1.7 s, 30 s and 4 min (n^2 / chunk); a container of a few hundred symbols opens at this level in about 80 microseconds (S2.7: 8 ms); it writes scratch files, 12 bytes per symbol (14 above 2^32 - 4 symbols), in `EsaOpenOptions.WorkDirectory` (default: the system's temporary directory) | an adversarial container that is consistent in every check |

**The modes** (`EsaAccessMode`): `Checked` (default) validates every index that is read from the file before it is used and bounds every walk: a damaged body is an `InvalidDataException`, never a read outside the mapping, a hang or a
crash. `Trusted` leaves those checks out of the hot loops (0-6 % faster by the gate measurement): **a corrupt file may crash the process, hang it or return garbage**. Use `Trusted` for a file this process wrote itself or after a
`Structure` open. See "Limits and guarantees".

### Texts that are not bytes

A container holds **one byte per symbol** (code units 0-255, at most 256 distinct, packed in ceil(log2 sigma) bits). A UTF-8 file is therefore a text of its bytes, and a pattern has to be the same bytes:

```csharp
using EsaSuffixTree utf8 = EsaSuffixTreeFactory.Open("cafes.sesa");
string needle = Encoding.Latin1.GetString(Encoding.UTF8.GetBytes("café"));   // the two bytes C3 A9 as two chars
utf8.CountOccurrences(needle);       // counts the UTF-8 "café"
utf8.CountOccurrences("café");       // 0: U+00E9 as one char is the single byte E9, which does not occur
utf8.CountOccurrences("cafć");  // 0: a code unit above 255 never occurs in a container
```

The in-memory tree takes any `string` (UTF-16 code units, lone surrogates and U+0000 included; a surrogate pair is two symbols) and any alphabet up to 65,536 distinct code units.

### Threads and disposal

```csharp
using EsaSuffixTree shared = EsaSuffixTreeFactory.Open("genome.sesa");
Parallel.For(0, 8, _ => { for (int i = 0; i < 1000; i++) shared.CountOccurrences("GATTACA"); });   // one tree, any number of readers

shared.Dispose();
shared.Contains("A");   // ObjectDisposedException (before any argument check), also from a thread that was already inside another call
```

Every read is safe for concurrent callers (the navigation pack is built once under a lock; the longest repeated substring is cached with a compare-exchange). `Dispose` is idempotent, does not wait, and
**a call that was in flight when `Dispose` ran completes with its answer**; the mapping is released by the last call to leave. A call that starts after `Dispose` throws `ObjectDisposedException`. The
results that read the mapping later (`Text`, `ISuffixIndex.Text`, the sequence of `EnumerateSuffixes`) count themselves as a call at every access. The protocol and its proof are in ADR-004 section 5a "1b.9g".

---

## Building a container

`EsaIndexBuilder.Build` (public, work package S2.12) builds the container file that `SuffixIndexFactory.OpenIndex` and `SuffixIndexFactory.Open` open. The text comes from an `IIndexInput`: `FromTextFile(path)` (a file of bytes, one letter per byte, no header and no line break), `FromFasta(path, FastaOptions)`, `FromStream(Stream, FastaOptions)` and `FromStream(Stream)`, `FromMemory(ReadOnlyMemory<byte>)`.

```csharp
using SuffixTree.Esa;

// a text file (one letter per byte), the defaults: four threads, PSI on, fsync on
EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile("genome.txt"), "genome.sesa");
Console.WriteLine($"{r.TextLength} letters, {r.ContainerBytes} bytes, {r.Seconds.Total:F1} s, RssAnon {r.RssAnonPeakMb:F0} MB");

// a FASTA file: the letters of the records are the text, the container gets a record table (format 1.1) unless RecordTable is false
EsaIndexBuilder.Build(IIndexInput.FromFasta("genome.fa", new FastaOptions { NPolicy = FastaNPolicy.Keep }), "genome.sesa");

// a stream (a pipe, standard input, a GZipStream): read once into a clean copy in the scratch directory, which the build needs and empties
using var gz = new System.IO.Compression.GZipStream(File.OpenRead("genome.fa.gz"), System.IO.Compression.CompressionMode.Decompress);
EsaIndexBuilder.Build(IIndexInput.FromStream(gz, new FastaOptions()), "genome.sesa", new EsaBuildOptions { ScratchDirectory = "/big/disk/scratch" });

// progress and cancellation
using var cts = new CancellationTokenSource(TimeSpan.FromHours(2));
var progress = new Progress<EsaBuildProgress>(p => Console.WriteLine($"{p.Phase} {p.Fraction:P0} {p.Elapsed.TotalSeconds:F0} s"));
try
{
    EsaIndexBuilder.Build(IIndexInput.FromTextFile("genome.txt"), "genome.sesa", new EsaBuildOptions { Threads = 8 }, progress, cts.Token);
}
catch (OperationCanceledException)
{
    // nothing is left on the disk, and a container that was at genome.sesa is as it was
}

// a build that can be continued: after a failure or a cancel the next call with the same input and options goes on after the last complete phase
var resumable = new EsaBuildOptions { Resume = true };
EsaIndexBuilder.Build(IIndexInput.FromTextFile("genome.txt"), "genome.sesa", resumable);

// a program with a user interface: make the Progress<T> on the UI thread (its callback runs there), run the build on another thread
var uiProgress = new Progress<EsaBuildProgress>(report => progressBar.Value = report.Fraction);   // on the UI thread
EsaBuildResult built = await Task.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile("genome.txt"), "genome.sesa", new EsaBuildOptions(), uiProgress, cts.Token));

// the scratch (about 12 bytes per letter) on a fast local disk, the container on a durable one
EsaIndexBuilder.Build(IIndexInput.FromTextFile("genome.txt"), "/durable/genome.sesa", new EsaBuildOptions { ScratchDirectory = "/fast/scratch" });
```

**Options** (`EsaBuildOptions`, an immutable record; every property has a default): `Threads` (4; at least 1; **an upper bound on the worker threads, not a promise**: the memory of the build is the invariant and the builder uses, in every parallel phase, the smaller of the value and the number of workers that the memory bound allows; a worker of the sort phases holds 24 bytes per record of a bucket out of an arena of 160 MiB per phase, 24 MiB at the default sizes, so six workers is the most that those phases run however large the value, and `EsaBuildResult.ThreadsUsed` says how many workers ran in parallel in the busiest phase of this build (what the stages started: not the value asked for and not the figure of the rule); a value above the number of cores is no faster, and no value is refused but one below 1), `Resume` (false; a failed **or cancelled** resumable build keeps its temporary container and its state, so that the next call continues; to discard them, build the same target without `Resume`, which removes them, or delete `<target>.tmp` and the scratch directory of the target), `Fsync` (true: the container is forced to storage before the rename that publishes it; false is for tests and scratch targets, where a power failure at the wrong moment may leave a target whose pages were never written), `ScratchDirectory` (null: **all the scratch is beside the target**; set: **all the scratch is in it**, the copy of a stream and the record table of a FASTA file in `<scratch>/<target file name>.tmp.in`, the scratch of the phases that sort and scan (about 12 bytes per letter at the peak) and the state of a resumable build in `<scratch>/<target file name>.tmp.d`, and only the temporary container `<target>.tmp` beside the target, because the rename is atomic inside one file system; a stream needs one; it must exist and be writable; the container is the same bytes with and without it), `IncludePsi` (true: the PSI section, which lets a reader serve suffix links without building the inverse suffix array; costs a fifth of the build time and 4 bytes per letter), `IncludeRmq` (false: the RMQ section; not with `Resume`) and `ChildCodec` (null: tagged up to 2^30 - 1 letters, packed above). Nothing of the experiment knobs of the internal builder (tunings, the scale rule, caps, hooks) is public. A value that cannot be used is refused before any file is made, with the name of the parameter (`input`, `target` or `options`): a null input or target, an empty or unusable target, a target whose directory does not exist, a target that is a directory or is the input file (or its `.tmp` or `.lock` file), `Threads` below 1, a codec that is not a member, a scratch directory that is missing, is a file or cannot be written to, `IncludeRmq` with `Resume`, a stream with `Resume` or without a scratch directory; a text of more than `IndexLimits.MaxContainer4` (4,294,967,292) letters is a `NotSupportedException` that names the limit (a text file is judged by its size before the build starts, a FASTA file or a stream as its letters are counted); an input file that is not there is a `FileNotFoundException`.

**The result** (`EsaBuildResult`, read-only data): `TargetPath`, `TextLength`, `AlphabetSize`, `ContainerBytes`, `FormatMinor` (0, or 1 for a container with a record table), `Resumed` and `ResumedStages`, `RecordCount`, `NodeCount`, `LongestRepeatLength`, `IncludesPsi`, `IncludesRmq`, `Seconds` (the wall seconds of every phase and the total), `RssAnonPeakMb` (null where the platform has no `/proc`), `ScratchPeakBytes` and `ThreadsUsed` (the largest number of workers that ran in parallel in any phase of this build, as the stages started them: what happened, not what the rule allowed and not the value of `Threads`; a stage that a resumed build finds done starts none, so a build whose parallel phases were all found done reports 1, the calling thread).

**The lock and the target.** A build takes the lock `<target>.lock` (an exclusive open of the file: the operating system gives it up when the process dies) before it creates, deletes or writes anything, and keeps it until it has removed what it made and, on success, renamed the container over the target. **A second build of one target, in this process or in another, with or without `Resume`, is refused with an `IOException` that names the target and the lock file, before it has touched a file (the spool of the other build's stream and the record table of its FASTA file included: the build makes its own only after it holds the locks, and removes them before it gives them up)**; a lock file that a killed process left does not block the next build; the file is removed by the build that owns it, while it still holds it (so that the name is never one that a later holder has made, and a lock file of another user never makes the next build fail with `UnauthorizedAccessException`). **The window of that removal is closed** (S2.12c): a builder that opens the name in the instant before the removal, or finds that a third party has made the name again, proves that the name is its own file (it sets the last-write time through its handle to a random value and reads it back through the name) and otherwise opens the name again (a builder whose open fails in the instant in which the holder has removed the name takes its next attempt at once instead of being refused with the runtime's sentence about the file; these retries have a counter and a bound of their own, 1,000, apart from the rule that the last of 50 consecutive answers "the name is not ours" keeps what it has, and end in a refusal that says that the open failed and the name was gone, not that another build holds the lock; the refusal that names the target and the lock and says that it is held is for an open that fails while the name exists); before this, two builds of one target could hold "the" lock at once under hot contention, and then one of them wrote through a mapping of a file that the other had truncated and the process died of a bus error (measured: three of four runs of five threads building one target). What no lock file can survive is something that is not a build removing or replacing the name of a lock that is held (a person, a tool that cleans a temporary directory): two builds can then run at once, and a build that loses its temporary container or its scratch ends with an `IOException` (measured: the name removed at every one of the ten phase boundaries of one build, with and without `Resume` on either side, and a second build run to its end during the pause, 40 of 40 cases left the reference container at the target; the second build finished, the first either finished or failed with a `FileNotFoundException`, a `DirectoryNotFoundException` or the refusal of the check of the file), but the interleaving of two builds that write the same files at the same moment has been seen to end the process. The container is written into `<target>.tmp` through the handle that created it (its working files are in `<target>.tmp.d` beside the target, or, with a `ScratchDirectory`, all of them in `<scratch>/<target file name>.tmp.d` and `.tmp.in`, which the lock of the scratch directory, `<scratch>/<target file name>.tmp.scratch.lock`, guards), forced to storage, checked to be the file that this build created, and renamed over the target: **the target is the complete container of this build or what it was before**, whatever happens to the process. Two builds may share a scratch directory when their targets have different file names; two targets of one file name in two directories that share a scratch directory are not built at the same time (the second is refused by the name of the scratch directory, and the scratch of its phases is as safe as the spool of its stream: a refused build touches nothing). A build removes from a scratch directory only the names of its own target.

**Progress** (`IProgress<EsaBuildProgress>`): a report is `(Phase, Fraction, Elapsed)`; every phase (`Scan`, `Create`, `Pack`, `SampleRanks`, `SuffixArray`, `LcpChild`, `Bwt` and `Psi` with PSI, `Rmq` with RMQ, `Checksums`, `Seal`; a phase that a resumed build finds done begins and ends at once) is reported at 0 when it begins and at 1 when it ends, the two passes over the input also between, at most four times a second; the fraction of a phase never decreases and the last report is `(Seal, 1)`, made just before the rename. Reports are made on the thread that called `Build`, one at a time, and none after `Build` has returned or thrown: **the contract is about the calls of `IProgress<T>.Report`**. A `Progress<T>` posts its callback to the synchronization context that was current when it was made, so its callback may run after `Build` has returned (that is what `Progress<T>` is for: use it as in the example above, made on the UI thread, with the build on `Task.Run`); a synchronous `IProgress<T>` of your own runs on the builder's thread and must not block. **An exception that the callback throws ends the build**: it is rethrown unchanged after the build has cleaned up as for a failure of its own. A null callback costs nothing.

**Cancellation.** The token is looked at before anything is created, at every phase boundary and every hook, before every 1 MiB block of both passes over the input, and inside the loops of the phases that sort and scan; a cancelled build throws `OperationCanceledException` (of the caller's token) after the cleanup of a failed build: the temporary container, the working directories, the copy of a stream and the lock are removed, nothing is published and a container that is at the target is not touched. **With `Resume` a cancelled build keeps what a failed build keeps** (the temporary container and the working directory with the record of the complete phases, so that the next call continues; the lock and the copy of a stream are removed; a resumable build that is cancelled at the end of a time slice is a feature: to discard it, build the same target without `Resume`, which removes both, or delete `<target>.tmp` and the scratch directory of the target). A token cancelled before the call throws before anything is created; a request that comes after the rename is ignored. The seconds from a request to the exception, per phase, at 10^8 letters are in ADR-005 section 7.3 ("as built").

**Failure.** A disk that is too small is an `IOException` before the long phases (the space of the container is reserved when it is created, and the free space for the scratch is checked first, **per volume**: the volume of the container for the container, the volume of the scratch directory for 12 bytes per letter, or one sum when they are one volume; the message names the directory); a FASTA that breaks the grammar is an `InvalidDataException` that names the line and the byte offset; an input that changed between the two passes is an `InvalidOperationException`. Whatever the failure, a build without `Resume` removes everything it made; with `Resume` it keeps the temporary container and the state of the complete phases for the next call.

**The Bench and the other ways.** The benchmark application builds through this class: `dotnet run -c Release --project apps/SuffixTree.Esa.Bench -- sesa build --input text.bin --work /big/disk/work --keep true` (the output is `out.sesa` in the work directory and the scratch is in it too, unless `--scratch <directory>` puts all of it elsewhere, say on `/dev/shm`, or `--scratch none` names no scratch directory; `--format fasta`, `--no-record-table`, `--n-policy keep|reject`, `--no-case-fold`, `--records concatenate|first`, `--stream true [--chunk 4093]`, `--threads`, `--psi`, `--rmq`, `--fsync`), and prints `path facade`; the flags of the experiments (`--scale-n`, `--lean`, `--lcp-tuple-bytes`, `--fill-at`, `--sparse`, `--rss false`, `--internal true`) and `sesa ab` keep the internal path. `sesa resume build ...` is the internal path with its kill points. `analysis/s1b-handoff/s1b.sh` is the whole chain (generate, build, verify, Structure level, queries) for 10^6 .. 3x10^9 letters; S1B-RUNBOOK.md is next to it.

**The FASTA grammar and the stream** (S2.11). A FASTA is read by a streaming parser (LF and CRLF, a byte order mark at the start, blank lines skipped, `;` comments refused, sequence data before the first header refused; `CaseFold` makes a to z upper case, `NPolicy.Reject` refuses a letter that is not A, C, G, T, `Records.First` indexes the first record and does not read the rest) in the two passes of PH0; no managed string is made and the memory does not depend on the number of records; the text is the letters of the records concatenated, and the container gets a record table, the optional section `DOCMAP` (kind 14: the name and the start of every record; format 1.1) unless `RecordTable` is false, in which case the container is byte for byte the container of the cleaned text. A stream is read once into a clean file in the scratch directory (n bytes of disk, deleted when the text is packed) and built as a text file; it needs a scratch directory and cannot be resumed. The grammar, the order of the errors and the byte layout of `DOCMAP` are in [ADR-005](../../../../docs/refactoring/suffix-tree-upgrade/adr/ADR-005-genome-scale.md) section 7.2.1 and 7.2.2.

What a build needs: four worker threads by default; a free disk of 25-26 bytes per character during the build (the container reserves 13.25-14.25, the scratch up to 12); a page cache of about the size of the packed text plus the difference-cover rank file (about 0.4-0.5 bytes per character) or the build slows by 1.7x at 0.7 of that floor and 5x at 0.5 (ADR-004 "1b.9d"); a peak anonymous memory of at most 320 MB at every n (about 150-165 MB measured from 10^8 to 5x10^8).

---

## The container format in one paragraph

A SESA file is a header page of 4,096 bytes (a 128-byte header with the magic `89 'S' 'E' 'S' 'A' CR LF SUB` written last, the text length, node count, longest repeated substring, the text's SHA-256 and a CRC-32C of
the header page and the section table, then a table of up to 62 entries of 64 bytes) followed by sections, each at a 64-byte aligned offset (4,096 from 1 MiB), all little endian with no pointers: the packed TEXT (b bits per
symbol, big-endian bit stream, 64 bytes of zero padding), the ALPHABET, the symbol COUNTS, the suffix array SA (4 bytes per rank, `SA[0] = n`), the LCP array (1, 2 or 4 bytes per entry with an overflow list), the child table
CHILD (4 bytes per rank, layout A, in a tagged or a packed codec), the optional PSI array and BUILD_INFO, each with its own CRC-32C (a container built from FASTA has one more optional section, DOCMAP, behind COUNTS, and is format 1.1). The same input and options give the same bytes. The full definition, the validation rules and the
amendments are in [ADR-003](../../../../docs/refactoring/suffix-tree-upgrade/adr/ADR-003-esa-container-format.md).

---

## Performance

Measured on one machine (4 vCPU Intel Xeon under KVM, 15 GB, Ubuntu 24.04, .NET 10.0.403, Release, defaults, tiered compilation and dynamic PGO on). Five fresh processes per row, median [min-max]. Warm unless stated.

| what | condition | figure | row |
|---|---|---|---|
| in-memory build, SA + LCP + child table | 10 Mbp random DNA, 1 thread | 1.138 s [1.118-1.174]; public `CreateEsa` 0.841 s [0.832-0.907]; 36 cold builds of the day 0.927 s; same-session libsais (SA only) 0.344 s | `results_1b9_rows.tsv:9,44`, `results_1b9_libsais.tsv` |
| in-memory build at 50 Mbp | random DNA | 5.23 s [4.52-6.82] | `results_1b9_rows.tsv:173` |
| size in memory | `dna_10m` | 10.00 B/char (text 1 + SA 4 + LCP 1 + child 4); `rep_10m` 11.00; `a^n` or `abab...` 13.00 (the LCP array needs 4 bytes per entry; measured by the reviewer at 5 Mbp) | `:22`, ADR-004 1b.9 A2 |
| container build, production chain | 10^8 symbols, 4 threads, fsync on | 17.9 s [15.9-19.4]; RssAnon 253 MB [247-256]; 13.25 B/char; 10 of 10 chains passed their 11 checks | `results_1b9_chain.txt` |
| count of 20-mers | 10 Mbp DNA, 1 thread / 4 threads, one shared tree | 647,176 /s [611,792-824,474] / 3,098,222 /s (3.96x of 783,122 on the same instrument) | `:202`, `results_1b9_abapp.txt` |
| locate of 8-mers | 1,000 patterns, 1 thread / 4 threads | 990,228 patterns/s (`FindAllOccurrences`), 2,173,239 (lazy `Locate`) / 4,841,674 | `:205,206` |
| MEM / MUM / anchors of a 100 kbp query | 10 Mbp text | 0.109 / 0.083 / 0.083 s first call, 0.075 / 0.051 / 0.056 s steady | ADR-004 1b.9 A8 |
| file-backed against in-memory tree | 4 threads, `Checked` | DNA 1.02-1.03 (count), 1.00 (locate); 20-letter text 0.934 (count), 0.967 (locate) | ADR-004 1b.9 table "file against memory" |
| `Trusted` against `Checked` | file-backed tree | 0-6 % faster | ADR-004 1b.9 A7 |
| first `Open` of a fresh process | 132 MB container | 15.2 ms [13.1-15.4] (JIT); 8.5 ms [7.4-8.6] with ReadyToRun; 12.9 us for the next `Open` in the same process | `results_1b9_open_r2r.txt` |
| first queries of a process | `Checked`, mapped | the first 10,000-20,000 run as tier-0 code, 10-40 ms in all | ADR-004 1b.9g |

Not measured: arm64, Windows, macOS, a text above 10^8 symbols in memory, the cold-cache latency of a query on a mapped file, the speed of a NativeAOT build, the same on a second machine.

---

## Limits and guarantees

### The table of size limits

One table of the sizes (review row R10: the library had five different maxima and no table). It is **generated from `IndexLimits.Table`** and a test (`IndexLimitsTests`) fails when this text and the table differ, or when a size of this README is not in the table; every refusal of a text that is too long quotes its constant (`Name = value`). The limits differ because the surfaces differ: a surface of 32-bit counters stops where its counters stop.

<!-- INDEX-LIMITS-TABLE:BEGIN (generated from SuffixTree.Esa.IndexLimits.Table by IndexLimitsTests; ESA_UPDATE_README=1 regenerates it; do not edit between the markers) -->
| constant | symbols | applies to | a text above it is refused with |
|---|---:|---|---|
| `IndexLimits.PackHeapLimit` | 268,435,456 | the inverse suffix array of a container on the heap: `RankOf`, `ExtendLeft`, and the suffix link of a container without PSI | `IndexSupport.Unsupported`; `NotSupportedException` at the member |
| `IndexLimits.MaxString` | 1,073,741,791 | a string that a member of a tree over a container returns (`LongestRepeatedSubstring`, `GetAllSuffixes`, `Text.Substring`, `Text.ToString`) | `NotSupportedException` at the member |
| `IndexLimits.MaxUkkonenText` | 1,073,741,823 | the Ukkonen tree, the v6 persistent tree and `EsaSuffixTreeFactory.Create(ITextSource)` (the node count 2n + 1 is an `int`) | `ArgumentException` at the factory |
| `IndexLimits.MaxInMemoryText` | 2,147,483,590 | the in-memory ESA, of a string and of a `PackedDnaText` (its suffix array of n + 1 entries is one array: `Array.MaxLength - 1`) | `NotSupportedException` at the builder |
| `IndexLimits.MaxFacadeText` | 2,147,483,590 | the 32-bit `ISuffixTree` surface over a container: `SuffixIndexFactory.Open`, `EsaSuffixTreeFactory.Open` | `NotSupportedException` that names `OpenIndex` |
| `IndexLimits.MaxContainer4` | 4,294,967,292 | a container with 4-byte positions: what the builder writes and `SuffixIndexFactory.OpenIndex` opens | `InvalidDataException` at the header reader; `NotSupportedException` at the builder |
| `IndexLimits.MaxStructureLevel` | 68,719,476,736 | the `Structure` validation level (the permutation bitmap of its linear pass is one array) | `NotSupportedException` at `Open` |
| `IndexLimits.MaxContainer5` | 1,099,511,627,772 | a container with 5-byte positions (format 1.1): what the reader opens (`SuffixIndexFactory.OpenIndex`); the builder does not write it; and a `PackedDnaText` (the longest TEXT section) | `InvalidDataException` at the header reader (`TEXT_LEN` above the limit); `NotSupportedException` at `PackedDnaText.Create` |
<!-- INDEX-LIMITS-TABLE:END -->

### What the code promises

What the code promises, what it does not, and where each statement is pinned. "ADR" is `docs/refactoring/suffix-tree-upgrade/adr/ADR-004-external-memory-construction.md` section 5a unless named.

| # | limit or guarantee | why | pinned by |
|---|---|---|---|
| 1 | **`Trusted` access can crash the process, hang it or return garbage on a corrupt file, by contract.** In 1,500 random damages of a container, 47 killed the process and 4 hung it in `Trusted` mode; the same 1,500 were refused or answered without a fault in `Checked` mode. | the hot loops have no bounds checks | `EsaAccessMode.Trusted` documentation; ADR "1b.8" (the corruption fuzz reads damaged files in `Checked` mode only) |
| 2 | **`Checked` never reads outside a section**: a damaged body is an `InvalidDataException`, at every validation level. It can still return a wrong answer when the damage is in range (a swapped suffix-array entry): only `Structure` catches that. | every value read from the file that is used as an index is validated first | `SesaReaderCorruptionTests`, the corruption lane of the harness (105,044 cases), ADR "1b.7f" |
| 3 | **What each level detects** is in the table above. `Structure` is a check for accidental damage: a container that is consistent in every check cannot be told from a valid one. | the checks compare the arrays with each other | `SesaVerifier` documentation, ADR "1b.7f" threat model |
| 4 | **A file that is truncated, replaced in place or deleted and rewritten while it is mapped can fault the process** (a bus error, `AccessViolationException`), in either mode. Replace a container by renaming a new file over it, never by writing into it. | a memory mapping reads the file system's pages; a bound check cannot see the file shrink | ADR "1b.7f" limit (d) |
| 5 | **Longest text: see the table of size limits.** The 32-bit surface (`SuffixIndexFactory.Open`, `EsaSuffixTreeFactory.Open`, `ISuffixTree`) takes a container of at most 2,147,483,590 symbols (`IndexLimits.MaxFacadeText`: its members build arrays of n numbers) and refuses a longer one with `NotSupportedException` that quotes the table and names `OpenIndex` (until S2.6 the 32-bit entries let the 56 sizes above the limit that an `int` still counts pass, and failed with an `OutOfMemoryException` at the first call that built an array). `SuffixIndexFactory.OpenIndex` opens a container of at most 4,294,967,292 symbols with 4-byte positions (`IndexLimits.MaxContainer4`) or of at most 1,099,511,627,772 symbols with 5-byte positions (`IndexLimits.MaxContainer5`, container format 1.1; the builder writes 4-byte positions only) and answers the long members (`ISuffixIndex`, `ISuffixIndexSearch`) at 64 bits; its 32-bit members answer what fits an `int` and throw `NotSupportedException` by name for the rest (`NodeCount` is an `int`: it throws when a tree has more nodes). The `Structure` level takes at most 68,719,476,736 symbols (`IndexLimits.MaxStructureLevel`, 2^36: its permutation bitmap is one array), at 4-byte and at 5-byte positions. The builder itself accepts up to 4,294,967,292 symbols. | positions and ranks are 32-bit in the arrays of the 32-bit surface and 4-byte (format 1.0) or 5-byte (format 1.1) in the container | `IndexLimits`, `IndexLimitsTests`, `OpenIndexLargeTests`, `EsaSuffixTree.EnsureTextLength`, `SesaHeaderReader` |
| 6 | **Containers hold byte texts only** (code units below 256, at most 256 distinct). A container whose ALPHABET has a letter above 255 is refused as damaged; there is no encoding option in the build commands, so a UTF-8 or UTF-16 text is indexed as its bytes. A query with a code unit above 255 finds nothing in a container (count 0, `Contains` false, `TryExtendRight` false). The in-memory tree and the old v6 format keep UTF-16. | the packed text stores b <= 8 bits per symbol | `SesaHeaderReader` ("the packed text holds code units below 256 only"), ADR-003 amendment of 2026-11-18 |
| 7 | **A locus is checked in O(1) and not exactly.** A tuple that cannot be a locus of this text (out of range, depth not matching its interval) is an `ArgumentException`; a locus of another text of the same size, or a hand-made one that has the shape of a locus, is accepted and gives a wrong answer. Pass loci only to the tree that produced them. | the contract leaves interpretation to the engine and an exact check costs a table walk | `EsaSuffixIndex.CheckLocus` and `Resolve`; demonstrated in `analysis/review/1b10_review.md` |
| 8 | **`Dispose` of an in-memory tree releases nothing at once.** It raises the flag (every later call throws `ObjectDisposedException`); the arrays and, once built, the pinned navigation pack are freed when the tree is unreachable and its finalizers have run. Only a tree over a container frees its mapping at `Dispose` (when the last call has left). | the arrays are managed memory that a call in flight reads without a lock | `EsaSuffixTree.Dispose` documentation; `FacadeLifetimeTests` |
| 9 | **No `fallocate`, no reserved disk.** On Linux the build reserves the container with `fallocate` (through `FileStreamOptions.PreallocationSize`), so a full disk at the start is an `IOException`, and it checks the free space (the container plus 12 bytes per character of scratch) before it starts. Where the platform or the file system cannot reserve (the BCL ignores the request on some file systems; macOS and Windows take the explicit path, not run here), the file is sparse and a disk that fills during the build is a fault of the process, not an exception. The growth of the LCP section is reserved by writing zeros on every platform. | the BCL reserves blocks only for a file it creates | ADR "1b.9d", `FullDisk1b9dTests`, `Reservation1b9dTests` |
| 10 | **The result of a navigation call may be the same variable as the locus.** `tree.TryExtendRight(l, c, out l)` (both overloads), `TryExtendLeft`, `TryParent`, `TryChild` and `TrySuffixLink` give the answer that two variables give, and `GetChildren(kids[1], kids)` may write the children into the array that holds the node (`Locate` may write its positions over the memory of the locus). A failed call assigns the default locus, so with one variable the old locus is gone: copy it first when you need it. (Until work package 1b.12 `TryExtendRight` and `TryExtendLeft` cleared `result` before they read `locus`: the call returned `false` for a string that occurs, or a locus of the wrong depth, or threw `ArgumentException`.) | `in` and `out` parameters can alias one variable, so every member reads what it needs from the locus before its first write to the result | `IndexAliasingTests`, `FacadeAliasingTests` (`TheResultMayAliasTheLocus` is the test of the review), `IndexAliasingPropertyTests` (random walks against the oracle); `analysis/review/1b10_review.md` (R01, section 9) |
| 11 | **`Resume` is off by default.** Without it an interrupted build removes what it made, a killed one leaves `<target>.tmp` and `<target>.tmp.d` (the latter in the `ScratchDirectory` when there is one), and the next build starts from the beginning after deleting them (also a build without `Resume` of a target whose resumable build failed or was cancelled: that is the way to discard the state). With it the build writes `state.json` and keeps the finished stages (a resume saves 70-94 % of a restart after a kill from the end of the LCP stage on); a failed or cancelled resumable build keeps 13 bytes per character on the disk. The lock `<target>.lock` is taken by every build since S2.12 (a second build of one target is refused with an `IOException` before it touches a file; before S2.12 two builds without `Resume` could publish the second one's half-written file). There is no directory `fsync`: a power loss can cost the newest stage or the final rename, never a wrong container (argued, not tested on a device). | the BCL cannot open a directory for `fsync` | ADR "1b.9e", "1b.9e.1", debt register G(1), G(4); ADR-005 section 7.3 (R02) |
| 12 | **Two targets of one file name in two directories that share a `ScratchDirectory` are not built at the same time** (the second build is refused by the name of the scratch directory); builds of targets with different file names share it freely. The scratch of the phases that sort (about 12 bytes per letter at the peak) is always beside the target (`<target>.tmp.d`): `ScratchDirectory` holds the copy of a stream and the record table of a FASTA file only. | the directory of the ingest is named after the file name of the target | ADR-005 section 7.3 (as built) |
| 13 | **What ran where.** Measured and tested on x86-64 Linux only. The arm64 CRC-32C path was compiled and checked against the table path in software, never run on arm64; Windows and macOS were not run; the guard-page tests need Linux `mmap` / `mprotect` (they are skipped elsewhere); a big-endian host is refused (`NotSupportedException`); a 32-bit process was not tried. The hand-off package for the owner's Mac (arm64, 3x10^9 symbols) is delivered, its run is pending. | no other machine was available | ADR "1b.9f"; `analysis/s1b-handoff/S1B-RUNBOOK.md` |
| 14 | **The first `Open` of a fresh process is JIT-bound**: 13-15 ms against the 10 ms gate of the plan (7.4-8.6 ms with ReadyToRun of `SuffixTree.Esa.dll`, 13 us for the next `Open`). The gate is recorded as not met on the plain JIT. | the reader code is compiled at its first call | `analysis/bench/results_1b9_open_r2r.txt`, ADR "1b.9" A9 |
| 15 | **The gate at four threads on a 20-letter text is not met as written**: the file-backed tree counts at 0.934 of the in-memory tree (locate 0.967). The facade is not the cause (it is 0.99-1.015 of the index behind it): the 5-bit packed symbol is decoded at every step of the descent. DNA is at 1.02-1.03. | a text of 20 letters needs 5 bits per symbol in the file | ADR "1b.9" open point 1, "1b.9g.1" |
| 16 | **The reader protocol has a cost and platform assumptions.** Calls publish themselves with plain stores (no atomic, no fence); `Dispose` runs one process-wide memory barrier, which interrupts every core that runs a thread of the process (0.1 us when idle, 7-11 us with threads spinning, milliseconds when a core is descheduled), so opening and disposing thousands of containers per second is not free. Its safety rests on `Interlocked.MemoryBarrierProcessWide` being a real barrier (Linux `membarrier`, kernel 4.14 or later, or the runtime's own fallback). The x64 half of the proof was run; the weak-memory (arm64) half is an argument. `Dispose` does not wait: a reader that never returns holds the mapping. | the asymmetric protocol moves the cost from every call to `Dispose` | ADR "1b.9g" (lemmas 1-3, "Limits of the protocol") |
| 17 | **Cold-cache latency is not measured.** Every throughput figure is warm; the first queries of a cold mapped file pay page faults. | not asked of the gate | ADR "1b.9" limits |
| 18 | **Memory is 10 B/char in memory plus the caller's string; the navigation pack adds 4.13 B/char** the first time a suffix-link operation runs (`Parent`, `SuffixLink`, `ExtendLeft`, `RankOf`, `Lcp`, `Lca`, anchors, MEM, MUM, longest common substring). A repetitive text costs more (`rep_10m` 11.00, `a^n` 13.00 B/char in memory, 17.1 with the pack). `Support(IndexOperation)` reports `Degraded` until the pack exists. | the pack is built on first use | `EsaSuffixIndex` documentation, ADR-001 section 6 |
| 19 | **Result order.** `FindAllOccurrences` and `Locate` return positions in suffix-array order, not ascending; the representative of `LongestRepeatedSubstring` on a tie is the lexicographically smallest, and the text position reported for a longest common substring or an anchor is the first occurrence the navigator offers (another valid one than the Ukkonen tree's, for example). | the suffix array is the order | `ISuffixTreeSearch` remarks; differential tests compare these members as sets or by property |
| 20 | **The `Structure` open writes scratch files**: the distribution of the suffix array that checks the LCP and PSI arrays in one linear pass is 12 bytes per symbol at its peak (14 for a text above 2^32 - 4 symbols), and the lcp-interval stack spills when the tree is deeper than 4 Mi levels (32 bytes a level: a text like `a^n` of more than 4 million symbols). Both live in one subdirectory `esa-structure-*` of `EsaOpenOptions.WorkDirectory` (default: the system's temporary directory; made when it is missing), which the open removes when it ends, also when it fails. A text of 10^9 symbols needs 12 GB there. | the pass must not grow in memory with the size of the text, and must not read a section at random | `StructureLinearPassTests`, `SesaVerifierTests`, `StructurePass` |
| 21 | **Caller errors on a container-backed `Text` are the caller's errors** (review row R06, closed). `file.Text[file.Text.Length]` is `IndexOutOfRangeException`, `Text.Substring` / `Text.Slice` with an out-of-range argument are `ArgumentOutOfRangeException`, and the long `Text.SymbolAt` / `CopyTo` are `ArgumentOutOfRangeException`, as for the in-memory tree; `InvalidDataException` is kept for a position that comes from the file (a damaged suffix array or table). | the text views check the caller's arguments first and the file after | `TextViewTests` (S2.3), `FacadeTextCallerErrorsTests` (S2.6: the tree through both entries, both access modes, two levels) |

---

Samples compiled and run on commit 04620cd5 (the head of branch `claude/stoic-maxwell-0olr2z` when the samples were run; `src/` and `apps/` are those of `12495c3e`), .NET 10.0.403, x86-64 Linux: the six `csharp` blocks of this file were extracted and run verbatim, in order, against containers built with the Bench command.
The sample "A container of any size: the long API" was added by work package S2.6 and its calls were run, over a container of 12 symbols instead of `genome.sesa`, by `OpenIndexTests.TheReadmeSampleOfTheLongApi_RunsAsWritten`.
The second sample (the walk) was changed by work package 1b.12 (its loop advances one variable) and compiled and run again on commit `08c904cd`, same runtime and machine: its comments (count 2, `GetChildren` 6 children of the root, edge symbol `a`, `abra` explicit, the link of `abra` with count 2) are what it prints.
Tests: `tests/SuffixTree/SuffixTree.Esa.Tests` (default set 5,051 passed + 37 skipped in 13 min 35 s, Release; categories Exhaustive, Fuzz, Vectors and the checked build `-p:EsaBounds=true` are run by hand, see `docs/refactoring/suffix-tree-upgrade/PROGRESS-S1.md`).
Design and evidence: `docs/refactoring/suffix-tree-upgrade/` (`PLAN.md`, `BENCHMARK.md`, `adr/ADR-001` to `ADR-004`).
