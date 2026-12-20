Results of the package S2.17 (sesa resume build --format fasta: resume of a FASTA build, its state bound to the file; the two items carried from S2.16b). Small files only: no text, FASTA or container.
Scripts: ../s2/gate_s217/ (kill_rehearsal.py with the modes prep, rehearse, head-today, refusals, damage, identity, pins, cost; run_g10.py; arms_time.py; rss_cell.sh; each with a header that says how to rerun);
the production mutants ../mutation/run_s217_mutants.py; the checker's mutants ../s1b-handoff/mutation_s2/ (kill_table_s217.tsv: 73 of 73). Units: seconds, MB = 10^6 bytes, hashes are SHA-256.

F1, the rehearsal written first and RED on the head (the binaries of the head de314f36, published from a source archive):
  rehearsal_head_10m.tsv (+ .summary.txt)   391 cells at 10^7 letters, PSI on: all RED (the head's `sesa resume build` has no --format): CELLS run=391 pass=0
  head_today_10m.tsv, head_today_100m_attempt1.tsv, head_today_100m.tsv   what the head does today: `sesa build --format fasta` killed in PH2/3, PH4/5, the seal and run again: a full rebuild
                                              (attempt 1 at 10^8 took the first, cold build as the uninterrupted one: 1.081, 0.961, 0.884; attempt 2 the median of three: 0.994, 1.019, 0.934)
F2, the rehearsal on the change (B), every cell a real kill -9 and the same command again, the container and every section compared, the resume shown real (the stages that the marker commits were kept):
  rehearsal_b_10m_psi.tsv        391 cells, 391 pass (17 variants x (20 markers + 3 timed kills)); rehearsal_b_10m_psi_attempt1_killed_by_restart.tsv: the first call, killed by a restart of the machine at 12 cells (rerun from its start)
  rehearsal_b_10m_core.tsv       357 cells, 357 pass (PSI off: 18 markers + 3)
  rehearsal_b_100m_psi.tsv       391 cells, 391 pass at 10^8 letters
F3 / F4 / F6(c):  refusals_10m.tsv (14 of 14), damage_10m.tsv (11 of 11), pins_10m.tsv (the 7 FASTA containers that S2.16 pinned, Resume off and on), identity_10m.tsv (17 variants: the head's `sesa build --format fasta` = B with Resume off = B with Resume on)
F5:   f5_rss.tsv (both samplers, Core, Resume on; text and FASTA at 10^8, FASTA at 5x10^8)
F6:   chains_100m.txt, chains_500m.txt (the eight chains of s2.sh, all RESULT: PASS), refs_mine.tsv (s2.sh refs of those eight runs, byte for byte reference_hashes_s2.tsv), s1_table.tsv (the S1 table, 12 of 12, binaries B1), s1_table_final.tsv (again with the final binaries)
F7:   f7_arms_dna.tsv, f7_arms_genome.tsv (+ _summary.txt): Resume on against off, FASTA, 10^8, alternating pairs with the null, ten rounds pooled
F8:   f8_arms_<dna|genome>_<on|off>.tsv (+ _summary.txt): the text path of the head against the change, 10^8; f8_arms_dna_off_attempt3.tsv: nine balanced rounds; f8_arms_dna_off_AAA_diagnostic.tsv: the head against itself in three arms
F9:   selftest_s2.txt (first run, binaries B1), selftest_s2_final.txt, selftest_s1b.txt, selftest_s1b_final.txt, f9c_dna_10m_attempt2.txt, f9c_multi10_attempt2.txt (s2.sh fasta killed after 1.6 s and called again: RESULT PASS with the gate R4), f9c_filelist.txt
F10:  checker_red_head.txt (the checker's hole, red on the head), g10_new_test.tsv and g10_unmutated.tsv (the lock test alone, 10 of 10 killed under G10, 10 of 10 green without), g10_official_x10.tsv (the runner of S2.16b, ten runs, 10 of 10 killed),
      ../s1b-handoff/mutation_s2/kill_table_s217.tsv (73 of 73), tests_red_on_stubs.txt (the tests of the change against the stubs: 23 of 30 red)
F12:  mutants_prod_run1.tsv (61 mutants: 50 killed, 11 to look at), mutants_prod_run2.tsv (the 11 on the text of the tests that followed), mutants_prod_run3.tsv (16 on the final text)
F15:  f15_cost_100m.tsv (attempt 2), f15_cost_100m_attempt1.tsv (a refusal case that hit the grammar error of an N under reject)
F13:  policy_*.txt: the logs of run_package_end_policy.sh on the final head 78fd46d8 (progress, python, workflow, build_release, default + skips_default, persistent, emproto, exhaustive, fuzz, harness + harness2 with their reports (seeds 20261216 and 20261217), large + large_summary, build_checked, checked + skips_checked); the lines of single skipped tests are left out of default, checked and emproto (the skips_* files hold the accounting).
F16 (added after the run): policy_build_release_RED_head_c765327f.txt (attempt 1: the Release build with the repository's analyzers, rc 1, four errors) and policy_build_release.txt (attempt 2, rc 0, 0 warnings).
Reruns on the programs of the final head 78fd46d8 (the production change of that commit is the declaration of one exception): refusals_10m_final_head_78fd46d8.tsv/.txt (F3, 14 of 14), damage_10m_final_head_78fd46d8.tsv/.txt (F4, 11 of 11), selftest_s2_final_head_78fd46d8.txt (142 passed, 0 failed, 0 skipped), selftest_s1b_final_head_78fd46d8.txt (94 passed, 0 failed).
