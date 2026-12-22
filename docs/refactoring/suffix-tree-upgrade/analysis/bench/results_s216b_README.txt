Result files of the work package S2.16b (the builder's RssAnon between 4x10^8 and 5.2x10^8 symbols on repeat-rich text; row H12 of S2.16). Small files only: no input text, no container. MB = 10^6 bytes, a GB 10^9.
The rows are in PROGRESS-S2.md, section "S2 2026-12-15 S2.16b pre-registered rows" (written before any measurement); the record with the numbers and the verdicts is the section "S2.16b agent hand-off (awaiting orchestrator verification)".
The scripts and drivers are analysis/s2/gate_s216b/ (README.md there); the machine: 4 vCPU (Intel Xeon 2.30 GHz, L3 504 MiB), 15 GB, Linux x86-64, native, .NET 10, four threads, fsync on, DOTNET_gcServer=0, no other DOTNET_ variable (row B7 sets one in the environment of the measurement).
H or A = the head 5649a929 (published to a directory of its own), B or N = the change (code head adb43c04), C = a scratch build of the change with N_base lowered to 12 Mi (never committed; question 1).

By row:
  B1  results_s216b_cause/ (one directory per run: bench.out = the Bench's rows and markers, run.txt, independent.json, gcprobe.series.gz = the driver's series every 50 ms (RssAnon, the collector's counters, GarbageBound.Forced),
      smaps.series.gz = the outside sampler's split every 100 ms (managed heap, [heap], thread arenas, rest), independent.series.gz = the package's sampler every 100 ms, gcprobe.series.markers = the Bench's markers with the wall clock),
      results_s216b_cause_table.tsv and results_s216b_cause_tables.txt (analyze_cause.py: per interval between two markers the peak RssAnon of the three samplers, the split at the peak, the managed bytes, the allocation, the collections and the pause),
      results_s216b_cause/*_ticks.tsv (the runtime's allocation ticks by phase and type, 5.0x10^8 and 5.21x10^8). The runs: headA_g450m, g500m, g520m, g521m, g600m (the head, genome-like Core), headA_g500m_atmarkers and _every1s (probes that force
      a collection from outside the build), the two _ticks runs.
  B2  results_s216b_red_dotnet_head.txt, results_s216b_red_checker_head.txt, results_s216b_red_filelist_head.txt: the new tests run against the head's code (red) before the fix.
  B3 / B4 / B7  results_s216b_grid.tsv (one row per build: head A, change B or scratch C, kind, n, profile, Resume, tag, build seconds, the build's own sampler's peak and the independent sampler's peak, the phase peaks, the container's size and SHA-256, the environment,
      the exit code; tags a = the head, b = the change, ra / rb = Resume on, fa / fb = Full, k1 = the killed and resumed build, c1 = the first N_base probe (a constant that the builder does not read: the change's own figures), c2 = the N_base probe),
      results_s216b_grid_summary.tsv (summarize_grid.py: per cell the worst of the repeats of the larger of the two samplers, the margin, the registered number, A against B),
      results_s216b_host_grid.tsv (the cells of the host row; the first "A h-unset" row has the wrapper's status 2: finding 5, repeated as h-unset2).
  B5  results_s216b_s1table_B.tsv (the 12 builds of the S1 table with the change), results_s216b_refs_* (the eight reference runs: the written table and its cmp with the committed one, the checker's output with I3, the form, the log, the run directories),
      results_s216b_resume_kill_build1.out (the build killed in the LCP stage) and _build2.out (resumed: skipped packed,sa).
  B6 / B6b  results_s216b_time_arms.tsv (arms_time.py: one row per build: cell, round, arm H / Hn / N, exit code, the Bench's total_s, wall_s, RssAnon, the collections that GarbageBound forced, collections of generations 0 - 2, the pause in ms, MB allocated),
      results_s216b_time_summary.txt (the ratios, the null, the per-round medians), results_s216b_probe1e9/ and results_s216b_probe1e8/ (GcProbe runs: the forced collections and the pause of the builds at 10^9 and 10^8).
  B8  results_s216b_selftest_s2.txt (123 passed, 0 failed, 0 skipped) and results_s216b_selftest_s1b.txt (94 passed, 0 failed), analysis/s1b-handoff/mutation_s2/kill_table_s216b.tsv and mutants_s216b.diff (55 mutants), results_s216b_coverage.txt (coverage_s2.py: 1,270 of 1,270),
      results_s216b_filelist_mutant.txt (s2.sh filelist without --closure: both tests red).
  B9  results_s216b_policy_results.txt (analysis/ci/run_package_end_policy.sh on the merged head 56d68822: the progress log, the totals of every stage, the skip accounting, the reports of the two harness seeds; the extra projects SuffixTree.Tests and SuffixTree.Mcp.Core.Tests) and results_s216b_policy_large_summary.md (the Large report). The trx files (32 MB each) and the full logs stay in the work directory.
  B10 results_s216b_grep.txt.
  B12 results_s216b_mutants.tsv (analysis/mutation/run_s216b_mutants.py).
