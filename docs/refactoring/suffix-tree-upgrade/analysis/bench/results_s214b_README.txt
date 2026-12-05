S2.14b measurements: what each results_s214b_* file is (the record is the section "S2.14b agent hand-off" of PROGRESS-S2.md)

Instruments (all managed code that reads files, no change of the process under test):
  s214b_rss_series.py / run_s214b_series.sh   every second: RssAnon and RssFile of /proc/<pid>/status and the anonymous resident pages of /proc/<pid>/smaps by kind: [heap] (the brk heap of the C library), arena (a glibc thread-arena
                                              heap: a 64 MiB aligned region split into an rw part and a ---p part), big (anonymous mappings of 33 MiB and more), small (smaller anonymous mappings: the managed heap, and
                                              mmap'ed blocks below that size; neighbouring mappings merge into one), file_anon (private pages of files). Columns: t_s, rssanon_mb, rssfile_mb, threads, heap_mb, arena_mb, n_arena,
                                              big_mb, n_big, small_mb, n_small, file_anon_mb. UNIT OF THE SERIES: MiB (2^20 bytes; kB / 1024 of the kernel). The rows of the Bench (results_s214b_rssanon.txt) are MB (10^6 bytes),
                                              the unit of the gate: 160 MB = 152.6 MiB. The poll misses a peak shorter than a second; the Bench's own 10 ms sampler is the figure of the gate.
  the probes of the cause (temporary, NOT committed: they changed no behaviour and are described here so that a run can be repeated):
      allocation log     NativeArena.Allocate / ReleaseTo / Dispose wrote one line (seconds since the first block, A or F, managed thread id, payload bytes, name) for every block of 256 KiB and more
      GC log             a background thread of the Bench wrote every second: GC.GetTotalMemory(false), GC.GetGCMemoryInfo (heap size, committed bytes, fragmentation), the collection counts of the three
                         generations and GC.GetTotalAllocatedBytes(false); the GC memory info is empty (0) until the first collection of the process
      allocation ticks   an EventListener on the runtime's GCAllocationTick events (100 KB of allocation a tick) summed the bytes by the type of the object that crossed the tick, every 10 s and at exit

The cause, in the order of the files (HEAD = the S2.14 head):
  results_s214b_cause_series_head_5e8.tsv, _detail_head_5e8.txt      the head at 5x10^8 symbols: PH3 leaves [heap] 25 MiB and three thread arenas of 20 MiB behind (the 24 MiB leaf sorters of its four workers), RssAnon 99 MiB through the end of PH3
                                                                     and the start of PH4; PH4's blocks (4 x 30.5 MiB of Phi and rank arrays, mapped) come on top: the plateau of 231 MiB
  results_s214b_cause_series_head_1e9.tsv, _detail_head_1e9.txt      the head at 10^9: the same, 104 MiB kept, plateau 265 MiB (278 MB by the Bench)
  results_s214b_cause_allocs_head_1e9.tsv                            the blocks of 256 KiB and more of a build of 10^9 symbols: PH1 four workers x (8 + 8 + 4 + 4 MiB), freed at 5.63 s, one window of 16 MiB; PH3 four workers x 24 MiB, freed at the end of
                                                                     PH3 (87.9 s); PH4 B1 one block of 1 MiB and one of 4 MB, B2 two tasks x (2 x 32,000,000 + 1,000,000 + 1,048,572 + 4,128,768) bytes, B3 32,000,000 + ..., PH5 2 x 4 MiB
  results_s214b_cause_gc_head_1e9.tsv                                managed memory of the head at 10^9 (no collection until PH4: the runtime's generation 0 budget of this machine class is 250 MB)
  results_s214b_step1_*                                              step 1 (blocks from 128 KiB backed by mapping-sized blocks): PH3's and PH1's blocks are returned; the garbage bound of S2.14 still collects generation 0 only every 8 MB: the
                                                                     committed managed heap is 34.5 MB for a heap of 10 MB through PH4 above 64 chunks (step1_gc), RssAnon 189.7 MB at 10^9
  results_s214b_step2_*                                              step 2 (the bound collects the whole heap and decommits; every 8 MB here, every 2 MB in the final): committed 8.6 MB, RssAnon 173.9 MB at 10^9
  results_s214b_step3_*                                              step 3: at 1.5x10^9 PH3 is the peak (181 MB): its write buffers come from ArrayPool<uint>.Shared, which keeps 32 arrays of a size per core; the allocation ticks name uint[] (62 MB by
                                                                     the end of PH3, growing 0.8 MB a second); the final code (results_s214b_rssanon.txt, last blocks) has the pool of the sort: PH3 133 MB at 1.5x10^9, the peak is PH4's 162 MB
  results_s214b_ticks_model3e9.txt                                   the same listener over the whole scaled-geometry model of 3x10^9 symbols (head code, before the changes): uint[] 147 MB (PH3: 3,000 leaves) and SafeFileHandle 117 MB (PH4: 1.8 M flushes)

The result files of the gates:
  results_s214b_rssanon.txt                                          the rows of the Bench builds, one block per run (head, steps, final)
  results_s214b_identity.txt                                         the SHA-256 of the containers on the final code and on step 2b
  results_s214b_model3e9.txt                                         the scaled-geometry model of 3x10^9 symbols at 10^8 symbols (head and final) and what it does not carry
  results_s214b_series_final_5e8.tsv / _1e9.tsv (+ detail)           the time series of the final code
  results_s214b_arms_*                                               the alternating-arms sessions (time of the build at 10^8 and 5x10^8, time of the Structure level at 5x10^8) with the null arm
  ../mutation/results_s214b_mutants.tsv                              the audit (84 mutants: 79 killed, 5 equivalent argued in s214b_equivalent.py)
  results_s214b_policy_*                                             the package-end policy
