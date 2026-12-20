results_s218_* (work package S2.18; small files only; no absolute path of a checkout or a scratch directory)

results_s218_red_head.txt              T1: the build of the tests of (A) on the head: the output (they do not compile; with the interface stubbed, the members that do not exist)
results_s218_release_first.txt         T11: the first Release build with the repository's own analyzers (after the first production change), tests and Bench: 0 errors, 0 warnings
results_s218_release_final.txt         T11: the same on the final head
results_s218_large_t3.txt              T3: the four generated cells (a^n at 2^31 + 10 and 2^32 + 10, (ab)^m and (a^1000 b)* at 2^31 + 10): the counts of the traversal and of the walk, the closed form's test passed
results_s218_t2.txt                    T2, T6, T7, T14, T15: the lines that the tests print (containers and texts compared, the damage table, the frames, the scans)
results_s218_t4.tsv, _t4_summary.tsv   T4: one row a run (cell, mode: open / t64 / walk / t32), then the verdict of a cell; MB = 10^6 bytes; seconds are wall-clock of the traversal alone (the container opened before)
results_s218_t5_attempt1_<cell>.tsv    T5, T6: every run of the arms A (head), B (change), N (the head again: the null) and T (the 64-bit traversal), attempt 1, per cell: round, arm, mode, seconds, exit code, nodes, own RssAnon peak (MB)
results_s218_t5_attempt1_summary.json  the summary of attempt 1 per cell (medians, A / B, the null, the per-round ratios, T64 / B32)
results_s218_t5_attempt2_<cell>.tsv    attempt 2: the same without the arm T, with the CPU time of each run (seconds, user + system)
results_s218_t5_attempt2_summary.json  the summary of attempt 2
results_s218_mutants.tsv            T12: the 147 single-site mutants of the production lines of the package (113 of the first design W, M, P, I, T and 34 of the line-by-line list L): the final result of each (killed, or argued equivalent), the first failing test or the argument, and the history of the runs that each was in
results_s218_t8_*.txt                  T8: the chains at 10^8 symbols (dna and genome), the self-tests, the file list
results_s218_policy_*                  T13: the package-end list on the final head

(T9, the checker: analysis/s1b-handoff/mutation_s2/kill_table_s218.tsv and kill_table_s218_attempt1.tsv)
