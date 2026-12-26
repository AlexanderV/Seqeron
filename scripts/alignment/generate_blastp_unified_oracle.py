#!/usr/bin/env python3
"""B09 WP114i (F505 ff., audit row R15-14h) oracle of `blastp -comp_based_stats <n>u` (unified p-values, `SetUnifiedP`) of the installed BLAST+ 2.12.0.
Every CASE is one run of generate_blastp_more_oracle.py (generated protein queries against generated subjects, a `makeblastdb` database or `-subject` FASTA, `-outfmt 5 -num_threads 1`, the whole case run TWICE
and byte-compared) with an `-comp_based_stats` text whose second character is `u` or `U`; the groups (320 cases each by default):
  unified_1u        `-comp_based_stats 1u` (composition-based scaling): related / biased / low-complexity / two-domain / repeat pairs, gap costs, E-values 1e-3 .. 1000
  unified_2u        `2u` and its spellings `Du` `du` `Tu` `tu` `2U` (conditional matrix adjustment)
  unified_3u        `3u` (unconditional matrix adjustment)
  unified_options   `1u` / `2u` / `3u` with the other options: the seven matrices, gap costs, word size, threshold, window size, `-seg`, `-soft_masking`, `-lcase_masking`, `-dbsize`, `-searchsp`, `-max_target_seqs`, `-max_hsps`
  unified_filters   `u` with `-qcov_hsp_perc`, `-culling_limit`, `-best_hit_*`, `-subject_besthit`, `-task blastp-fast` / `blastp-short`, `-query_loc`
  unified_sw        `u` with `-use_sw_tback`
  unified_subject   `u` in `-subject` mode and with several queries per run
  unified_refusals  `0u` `Fu` `fu` `4u` `u` `uu` `1x` `2 u` `3uX`, `u` with `-ungapped`, with `-use_sw_tback` + `-ungapped` and other forms the program refuses or reads as "no composition statistics"
blastp 2.12.0 adjusts the E-values of query k with the context of query k + 1 (blast_kappa.c reads the context after its loop over the frames), which for the LAST query of a run is memory behind
the context array (valgrind: invalid read of size 4, 16 bytes after a block of size 32): the output for the last query depends on heap garbage and differs from run to run. So every case has 2 - 5 queries,
the determinism check of the two runs covers the queries before the last (`deterministic` column: `1` both runs equal byte for byte, `2` the queries before the last are equal and the last query varies = the proof of
the undefined behaviour in that case, `0` the defined queries differ = would fail the corpus test).
Output files and the row format are those of generate_blastp_more_oracle.py (HSP rows OUT, one row per case OUT with `_cases`). The generator writes only into its own work directory; it REFUSES (SystemExit) an
output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_blastp_unified_oracle.py OUT.tsv.gz [cases-per-group] [seed] [group,group,...]      (needs BLAST+ 2.12.0; OUT is a relative path without `..`)"""
import importlib.util
import os
import random
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("more", os.path.join(HERE, "generate_blastp_more_oracle.py"))
more = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(more)

GROUPS = ["unified_1u", "unified_2u", "unified_3u", "unified_options", "unified_filters", "unified_sw", "unified_subject", "unified_refusals"]
BASE = {"unified_1u": "generic", "unified_2u": "generic", "unified_3u": "generic", "unified_options": "generic", "unified_filters": "filters", "unified_sw": "use_sw_tback", "unified_subject": "subject",
        "unified_refusals": "generic"}
FILTER_BASES = ["qcov_hsp_perc", "culling_limit", "best_hit", "subject_besthit", "task_fast", "task_short", "query_loc"]
ALL_MATRICES = ["BLOSUM45", "BLOSUM50", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250"]
TWO_SPELLINGS = ["2u", "2u", "2u", "Du", "du", "Tu", "tu", "2U", "DU"]
REFUSAL_TEXTS = ["0u", "Fu", "fu", "0U", "4u", "5u", "9u", "u", "uu", "Uu", "1x", "2x", "2 u", "3uX", "1ux", "1U", "3U", "Xu", "xu", "1uu", "2uu", "d", "D", "T", "t", "F", "f", "3u2", "2u1", "Du2"]


def ensure_queries(r, queries, subjects, kind):
    """2 - 5 queries per run (the last one is undefined behaviour of the program, the others are the oracle)"""
    target = r.choice([2, 2, 3, 3, 4, 5]) if len(queries) < 2 else len(queries)
    queries, subjects = list(queries), list(subjects)
    while len(queries) < target:
        q, subs = more.make_pair(r, r.choice(["related", "related", "biasq", "biass", "biasboth", "lowc", "twodomain", "repeat"]))
        queries.append(("q%d" % (len(queries) + 1), q))
        subjects += [("s%d" % (len(subjects) + 1 + j), s) for j, s in enumerate(subs)]
    return queries, subjects


def make_unified(r, group, i):
    base = BASE[group]
    if group == "unified_filters":
        base = r.choice(FILTER_BASES)  # the group of WP114h that builds the pairs on which that filter acts; only the composition statistics text is replaced
    elif group == "unified_subject":
        base = r.choice(["subject_fasta", "multi_query", "parse_deflines"])
    kind, o, queries, subjects, mode = more.make_run(r, base, i)
    o["comp_based_stats"] = None
    if group == "unified_1u":
        o["comp_based_stats"] = r.choice(["1u", "1u", "1U"])
    elif group == "unified_2u":
        o["comp_based_stats"] = r.choice(TWO_SPELLINGS)
    elif group == "unified_3u":
        o["comp_based_stats"] = r.choice(["3u", "3u", "3U"])
    elif group == "unified_options":
        o["comp_based_stats"] = r.choice(["1u", "2u", "2u", "3u"])
        if r.random() < 0.45:
            o["matrix"] = r.choice(ALL_MATRICES)
            o["gapopen"], o["gapextend"] = r.choice(more.MATRIX_GAPS[o["matrix"]])
        if r.random() < 0.2:
            o["word_size"] = r.choice([2, 3, 4, 5, 6, 7])
        if r.random() < 0.2:
            o["threshold"] = r.choice([9, 11, 13, 16, 18, 21, 26])
        if r.random() < 0.15:
            o["window_size"] = r.choice([0, 20, 40, 60])
        if r.random() < 0.2:
            o["seg"] = r.choice(["yes", "yes", "12 2.2 2.5", "10 1.8 2.0"])
        if r.random() < 0.1:
            o["soft_masking"] = "true"
        if r.random() < 0.1:
            o["lcase_masking"] = True
        if r.random() < 0.15:
            o["dbsize"] = r.choice([1000, 100000, 100000000, 3000000000])
        if r.random() < 0.15:
            o["searchsp"] = r.choice([5000, 12345678, 100000000000])
        if r.random() < 0.2:
            o["max_target_seqs"] = r.choice([1, 2, 3, 5])
        if r.random() < 0.2:
            o["max_hsps"] = r.choice([1, 2, 3])
        if r.random() < 0.3:
            o["evalue"] = r.choice([1e-3, 1, 100, 1000, 20000])
        if r.random() < 0.1:
            o["xdrop_gap_final"] = r.choice([10, 15, 40, 60])
    elif group == "unified_filters":
        o["comp_based_stats"] = r.choice(["1u", "2u", "2u", "3u"])
    elif group == "unified_sw":
        o["comp_based_stats"] = r.choice(["1u", "2u", "2u", "3u"])
        o["ungapped"] = None
        if o.get("gapopen") is None and o.get("matrix") is not None:
            o["gapopen"], o["gapextend"] = r.choice(more.MATRIX_GAPS[o["matrix"]])
    elif group == "unified_subject":
        o["comp_based_stats"] = r.choice(["1u", "2u", "2u", "3u"])
    elif group == "unified_refusals":
        o["comp_based_stats"] = REFUSAL_TEXTS[i % len(REFUSAL_TEXTS)] if i < len(REFUSAL_TEXTS) * 4 else r.choice(REFUSAL_TEXTS)
        j = i // len(REFUSAL_TEXTS)
        if j == 1:
            o["ungapped"] = True
            o["gapopen"] = o["gapextend"] = None
        elif j == 2:
            o["use_sw_tback"] = True
            o["evalue"] = 10
        elif j == 3:
            o["ungapped"] = True
            o["use_sw_tback"] = True
            o["gapopen"] = o["gapextend"] = None
    if o.get("ungapped") is True and group != "unified_refusals":
        o["ungapped"] = None
    queries, subjects = ensure_queries(r, queries, subjects, kind)
    return kind, o, queries, subjects, mode


def run_case(idx, group, kind, o, queries, subjects, mode):
    """more.run_case with the determinism check of the defined queries (all but the last)"""
    with tempfile.TemporaryDirectory() as d1:
        out1, cmd = more.run_blastp(d1, queries, subjects, o, mode)
        if out1 is None:
            out2, cmd2 = more.run_blastp(d1, queries, subjects, o, mode)
            return idx, group, kind, o, queries, subjects, mode, "dbrefused", cmd, [], [], {}, "1" if (out2 is None and cmd2 == cmd) else "0"
        out2, _ = more.run_blastp(d1, queries, subjects, o, mode)
        status, msg, rows, iters, st = more.parse(out1, d1)
        status2, msg2, rows2, iters2, _ = more.parse(out2, d1)
        full = out1.returncode == out2.returncode and out1.stdout == out2.stdout and out1.stderr == out2.stderr
        if status != "ok" or status2 != "ok":
            same = "1" if (status == status2 and msg == msg2) else "0"
        elif full:
            same = "1"
        else:
            last = len(iters) - 1
            prefix = [r_ for r_ in rows if int(r_[0]) < last] == [r_ for r_ in rows2 if int(r_[0]) < last] and iters[:last] == iters2[:last] and out1.stderr == out2.stderr
            same = "2" if prefix else "0"
        return idx, group, kind, o, queries, subjects, mode, status, msg, rows, iters, st, same


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    more.GROUPS = GROUPS
    original = more.make_run
    more.make_run = lambda r, group, piece: make_unified(r, group, piece) if group in BASE else original(r, group, piece)
    more.run_case = run_case
    more.main()


if __name__ == "__main__":
    main()
