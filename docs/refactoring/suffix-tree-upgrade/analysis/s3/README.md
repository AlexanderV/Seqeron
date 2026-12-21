# analysis/s3: the measurements of work package S3-0

Design, measurement and plan of stage S3 (both strands, matching statistics, seeds, collections, chaining, batch): [../../adr/ADR-006-both-strands-ms-seeds-collections-batch.md](../../adr/ADR-006-both-strands-ms-seeds-collections-batch.md), [../../PROGRESS-S3.md](../../PROGRESS-S3.md) (the rows M1 - M18 and D1 - D7 were registered before any measurement).
Nothing here is product code. The programs are compiled **into a copy** of the head's `SuffixTree.Esa` sources (`git archive`; the repository's own tree is never built for them), because they read internal types (`EsaNavigator`, `EsaNavigationPack`, `SaView`, `CompactLcp`, ...). Managed code only.

## How to rerun

```
export PATH="$PATH:$DOTNET_ROOT" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 SEQERON_BENCH_DIR=<bench directory with data/dna_10m.txt, dna_100m.txt, prot_1m.txt, ...>
scripts/build_probe.sh <work dir>                 # git archive of the head + the overlay + the console project -> <work dir>/bin/S3Probe.dll, HEAD.txt
scripts/run_s30.sh <work dir> [job prefix]        # the registered jobs, one at a time, resumable (a result file ends with "# done"); the build server is shut down before each
python3 scripts/aggregate.py results > results/SUMMARY.txt     # medians [min..max] over the fresh processes, the decision rules per process
python3 scripts/forecast_sum.py                   # row D4: the sums of the forecast table of PROGRESS-S3.md and the calibration
scripts/privacy_scan.sh <first commit> [<last>]   # row D6
```
The texts are the generated files of the earlier packages (`dna_10m.txt`, `dna_100m.txt`: random DNA of 10^7 and 10^8 symbols; `prot_1m.txt`: 20 letters, 10^6 symbols; `analysis/bench/gen`). Queries are made by the programs from fixed seeds (printed in each file). One job at a time on the idle machine; every file starts with the head that the program was built from, the load average before and after.

## Commands, rows and result files

| command (`S3Probe.dll`) | row | what | result files |
|---|---|---|---|
| `ms-self --cases 2000` | M1 small | ms[] by suffix links (A, the production walk copied), by the locus walk through PSI (B) and by repeated descent (C) against the brute force: 2,000 texts of nine families, 12,000 queries, 836,805 positions | `ms_self.tsv` |
| `ms --text dna_10m.txt` or `dna_100m.txt` (`--backing file`) | M1 large, M2, M3, M4 | the three algorithms on three queries (random, 1 % and 0.1 % substitutions), equality and ns/symbol, 5 rounds after 2 warm-ups, A' = the null; `--backing file` runs over a container with PSI in place (a row added after the run) | `ms_1e7_mem_p{1,2,3}.tsv`, `ms_1e8_mem_p{1,2,3}.tsv`, `ms_1e8_file_p{1,2,3}.tsv` |
| `ms --reps 0 --m 3400000 --dm 3400000 --m-desc01 3400000` | M1 large (the registered 10^7 query symbols per size) | equality only: 3 x 3.4 x 10^6 positions, A against B and A against C on every start | `m1x_10m.tsv`, `m1x_100m.tsv` |
| `forms --text dna_10m.txt` | M5 | the cost of the forms of the result: array, struct sink, interface sink, pull | `forms_1e7_p{1,2,3}.tsv` |
| `reads --text dna_100m.txt` | M7 | 20,000 reads of 150 symbols with 1 % substitutions: production MEM, production anchors, link walk and locus walk with the SMEM rule; 1 and 4 threads | `reads_1e8_p{1,2,3}.tsv` |
| `smem --cases 100000` | M6 | Li's definition, the rule on ms[] and the MEM-containment rule: three independent sets of query intervals | `smem.tsv` |
| `docs --text ... --r ... --what da,docof,list,dc` | M8 - M11 | a collection cut from the text at random points and joined with one separator letter: the document array, position to document (binary search and a rank bitvector), listing (slice and starts against the array), colour counting of documents | `docs_1e7_p*.tsv`, `docs_1e8_p*.tsv`, `docs_prot.tsv` |
| `docs --what cross,build` | M12 | (a) wrong counts of a text without separators, (b) the build time with a separator letter against without | `docs_cross_1e7.tsv`, `docs_cross_prot.tsv`, `docs_build_1e8.tsv` |
| `batch --text ... --backing mem` or `file` (`--sorted`) | M13, M17 | 10^5 queries on 1, 2 and 4 threads over one shared tree; the bytes allocated per call | `batch_1e7_{mem,file}_p*.tsv`, `batch_1e8_{mem,file}_p*.tsv`, `batch_1e7_mem_sorted_p*.tsv` |
| `strand --text ...` | M14 | the second strand on the query side: both / forward for count and locate, the reverse complement by a table, the build of `T # rc(T)` | `strand_1e7_p*.tsv`, `strand_1e8_p*.tsv` |
| `corpus --file mummer_suite_mgaps_real_oracle.jsonl.gz` | M15 | the recorded MUMmer 3.23 corpus (`-mum`, `-mumreference`, `-maxmatch`, `-b`): the ESA with the reverse strand on the query side, forward and reverse sets | `corpus.tsv` |
| (the repository's tests) | M16 | `command -v` of the MUMmer tools and the replay tests of the recorded corpora | `m16_replay.txt` |
| `shrink` | - | a debugging aid: the smallest case where the locus walk and the production walk differ | - |

`SUMMARY.txt` is the output of `scripts/aggregate.py`. Per-process files differ only in the process; the queries and seeds are the same, so the equality counts of three processes are one set of positions, not three.

## What changed between the first run and the registered runs, and what deviates from the registered text (stated, not hidden)

1. **A failed first run of the locus walk.** The first version used the production kernel `EsaNavigationPack.SuffixLink` on a pseudo node (the locus) for every case; for a **leaf** the kernel returns the leaf of the next suffix, which is the wrong interval when the new match length is not longer than the parent depth of that leaf. `ms-self` showed 20,566 differences in 125,654 positions (text `bba`, query `bbb`: 1 against 2). The walk was changed to apply the kernel (c2) to the interval directly (`PSI` of the two borders and `Borders` of the pyramid, no leaf shortcut) **before any registered run**; the figures of this directory are those of the corrected walk. The smoke runs at 10^6 symbols that debugged the programs were not registered measurements.
2. **The first attempt of the extra M1 run aborted** (exit code 134): the binary of the main session had no equality-only mode (`--reps 0`) and took the median of an empty list. The two result files of that attempt were removed; the jobs ran again with the second build (`m1x_*`), whose program differs from the first only by that mode. After the registered runs the literal default of the bench directory was removed from three source files (the directory is now taken from `SEQERON_BENCH_DIR` only): no behaviour changes with the variable set.
3. **Repeated descent (C) at 10^8 runs on the first 400,000 starts of the random and 1 % queries and on the first 50,000 of the 0.1 % query** (2,000,000 and 200,000 at 10^7), not on every start (it costs 3 - 8 microseconds a start); the ns per query symbol is per start that it ran, and the equality rows say how many starts each pair compared. The registered equality figure of 10^7 query symbols per size is met by the extra run `m1x` (10.2 x 10^6 positions for A against B and for A against C at each size).
4. **The RssAnon rows of M8, M11 and the memory sentence of M14 (c) are weak**: the printed difference of two samples is dominated by the arrays that the pass itself writes and by garbage that is not collected between repeats (it even reads negative for r = 10^5 at 10^8). What the passes hold is arithmetic: the output array plus `last[r]` and a stack of at most 16 frames of 16 bytes (the stack peak is printed). No peak sampler was run.
5. **M10 and M11 timings of the document array and of the stored count are of hot loops** (the same 20 or 40 intervals again and again, a stored read is 2 ns hot; a cold read is one cache miss); the descent that finds the node of the pattern is the same for both forms and is not timed.
6. **M12 (b)** is one process of one alternating series (3 builds of each variant after one warm-up) at 10^7 and at 10^8.
7. **M13** is 3 processes of 7 rounds each; the per-process factor of 4 threads has a wide range (the files print it); the tables of ADR-006 give the median of the three process medians with min and max.
