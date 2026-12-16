Results of the package S2.17 (sesa resume build --format fasta; the two items carried from S2.16b). Small files only: no text, FASTA or container.
Scripts: ../s2/gate_s217/ (kill_rehearsal.py and the others, each with a header that says how to rerun). Units: seconds, MB = 10^6 bytes, hashes are SHA-256.

F1, the rehearsal written first and RED on the head (binaries of the head de314f36, published from a source archive):
  results_s217_rehearsal_head_10m.tsv        one row per cell of the registered grid at 10^7 letters, PSI on: 17 variants x (20 markers + 3 timed kills) = 391 cells; every cell is RED
                                              (the head's `sesa resume build` has no --format: "unknown option"); results_s217_rehearsal_head_10m.summary.txt has the last line: CELLS run=391 pass=0 fail=391
  results_s217_head_today_10m.tsv            F1(b), 10^7: what the head does today: `sesa build --format fasta` killed (kill -9) in PH2/3, PH4/5 and the seal and run again with the same
                                              command: the rerun skips nothing (every phase runs again) and takes 0.99 - 1.15 x the uninterrupted seconds
  results_s217_head_today_100m_attempt1.tsv  F1(b), 10^8, attempt 1: the uninterrupted seconds are the FIRST (cold) build: ratios 1.081, 0.961, 0.884; the seal cell misses the registered 0.9
  results_s217_head_today_100m.tsv           F1(b), 10^8, attempt 2: the uninterrupted seconds are the MEDIAN of three builds: ratios 0.994, 1.019, 0.934 (the method changed, the number did not)
D(1), the checker's hole, red on the head:
  results_s217_checker_red_head.txt          the first failing assertion of the new test on the head's checker (a form without queries.status and queries.set_sha256 ends RESULT: PASS)
F10(2), the lock of GarbageBound.Abandon: results_s217_g10_new_test.tsv (the mutant G10, Abandon without its lock, against the new test alone: 10 runs, 10 failed) and
  results_s217_g10_unmutated.tsv (the same ten runs without the mutant: 10 passed); script ../s2/gate_s217/run_g10.py.
F14 / F3, tests first: results_s217_tests_red_on_stubs.txt (the new test classes against the stubs of the package: which cases are red, which are guards).
