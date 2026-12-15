Result files of the work package S2.16 (the hand-off package for 3x10^9 symbols and more). Small files only: no text, no container, no time series, no machine log.
The package is docs/refactoring/suffix-tree-upgrade/analysis/s1b-handoff/ (s2.sh and its steps, S2-RUNBOOK.md); the rows are in PROGRESS-S2.md, section "S2 2026-12-15 S2.16 pre-registered rows";
the hand-off record with the numbers is the section "S2.16 agent hand-off (awaiting orchestrator verification)" of the same file.

The machine: 4 vCPU (Intel Xeon 2.30 GHz, model 173), 15 GB, Linux x86-64, native (no Docker for the measured runs), .NET 10, four threads, fsync on. A byte is a byte, a MB is 10^6 bytes, a GB 10^9.

Run directories (one directory per run, label = <kind>-n<n>[-core][-<tag>]; the files are those that s2.sh writes, minus *.series.tsv, *.err, *.cmd):
  results_s216_runs/                    the official runs: the first set (eight runs, no tag; dna 10^8 and 5x10^8 and genome-like 10^8 and 5x10^8, Core and Full, reader on),
                                        the second set (tag b, attempt 2: fresh texts, fresh builds), the confirmation on the final scripts (tag f: dna 5x10^8 Full with Resume on, genome-like 5x10^8 Core)
  results_s216_runs_attempt1_second/    the second set of attempt 1 (tag b; the driver did not run the libsais step on it: see results_s216_h5_cmp.txt)
  results_s216_runs_probe/              the builder alone (reader off) at other sizes: genome-like Core at 2.5x10^8, 5.0 - 5.6x10^8 (cliff of the garbage bound), 6 - 9x10^8, 10^9 (Resume on and off); genome-like Core 5x10^8 with Resume on
  results_s216_runs_h6/                 the FASTA step (row H6): the benchmark files, the package's own multi-record files, with and without the record table, and the text containers they are compared with
  in a run directory: run.json, run.s2.json (the step's parameters), input.sums, plan.tsv, build.<k>.out / .rc / .sampler.json / .wall_s (the Bench's rows, the exit code, the independent sampler's summary), container.sha256,
  sections.tsv (SHA-256 and length of every section), sections_level.out, verify.out (e8-verify, eleven checks), structure.out, queries.out, engine.out (the rows "R engine ..."), libsais.out, docmap.json, records.tsv, twin.*

Forms and checks (the checker's output, `s2.sh check` over the whole data directory):
  results_s216_form_official.json / .md, results_s216_check_official.txt     data directory of results_s216_runs (18 runs)
  results_s216_form_probe.json, results_s216_check_probe.txt                  data directory of results_s216_runs_probe
  results_s216_form_h6.json, results_s216_check_h6.txt                        data directory of results_s216_runs_h6
  results_s216_check_attempt1_second.txt                                      the check of the first (all 16 runs) before the second set was made again

By row:
  H1  results_s216_h1_selftest_s2_native.txt (final head, 122 passed 0 failed 0 skipped), results_s216_h1_selftest_s1b.txt, results_s216_h11_image.txt (the same self-test inside the image)
  H2a results_s216_h2a_unit_tests.txt          H2b results_s216_h2b_coverage.txt
  H2c analysis/s1b-handoff/mutation_s2/ (kill_table_attempt1.tsv: 34 of 40 killed; kill_table.tsv: attempt 2, 40 of 40; kill_table_final.tsv: 43 of 43, three added after the run; mutants.diff, mutants_final.diff)
  H3 / H4  results_s216_runs/ and results_s216_form_official.json (summary of a form: python3 s2_summary.py <form.json>); results_s216_builder_rssanon.tsv (RssAnon of the builder against n)
  H5  results_s216_h5_cmp.txt, results_s216_h5_reference_second_attempt1.tsv, results_s216_h5_reference_second_attempt2.tsv (the committed table is analysis/s1b-handoff/reference_hashes_s2.tsv)
  H6  results_s216_runs_h6/, results_s216_form_h6.json, results_s216_check_h6.txt
  H7  results_s216_h7_filelist.txt
  H8  results_s216_h8_perf_cell.json / .ab.txt / .null.txt / .txt
  H9  results_s216_h1_selftest_s2_native.txt (section 7, the refusals of the pre-flight) and test_s2_preflight.py (in results_s216_h2a_unit_tests.txt)
  H10 results_s216_h10_disk_plan.tsv
  H11 results_s216_h11_image.txt
  A4  results_s216_a4_*      A5  results_s216_a5_grep.txt
  H12 (added after the run) results_s216_builder_rssanon.tsv and results_s216_runs_probe/

results_s216_builder_rssanon.tsv columns: kind, n, profile, resume, set, run, build_s, rssanon_mb (the build's own sampler, 10 ms), rssanon_independent_mb (s1b_sampler.py, 100 ms, from /proc/<pid>/status),
ph1_mb, ph23_mb, ph45_mb, seal_mb (the peaks of the phases PH1, PH2 + PH3, PH4 + PH5 and the seal).
