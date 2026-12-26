#!/usr/bin/env python3
"""B09 WP114j (F513 ff., WP114i leftover L1) oracle of the sequences that SHARE AN IDENTIFIER in one `blastp -parse_deflines` run of the installed BLAST+ 2.12.0.
The program resolves a sequence by its identifier through the object manager: when two sequences of the run (a query and a subject, two subjects, two queries) hold the same identifier, the later one is read from the first (its residues in
the search, its title / length / residues in the report), an unequal length ends in a `CSeqVector_CI` error (a query: an iteration with an `Iteration_message`, a subject: the whole run). Every CASE is one run (generated protein
queries and subjects that are variants of each other, a `makeblastdb` database or `-subject` FASTA, `-outfmt 5 -num_threads 1`, the whole case run TWICE and byte-compared). The groups (320 cases each by default):
  dup_qs            a query and a subject share an identifier (-subject), every form of identifier, equal / shorter / longer residues
  dup_ss            two subjects share an identifier (-subject): the second searched with the first one's residues cut to its length; a longer second ends the run
  dup_qq_subject    two queries share an identifier (-subject): the second iteration is the first query's (title, length), a longer second is an error iteration
  dup_qq_db         two queries share an identifier (-db)
  dup_db_ordid      queries named `gnl|BL_ORD_ID|k` (the identifier of the k-th subject of a database), with and without a second query of the same identifier
  dup_text_forms    text identifiers (gb emb dbj tpg tpe tpd ref sp tr pir prf gpp nat): the accession (packed or not), version, name, type and case of the second identifier against the first
  dup_other_forms   local / gi / bbs / bbm / general / pdb / patent identifiers: case, leading zeros, the `lcl|x` = `x` and `1ABC_A` = `pdb|1ABC|A` forms
  dup_chains        defline of several identifiers (the best-ranked is looked up, all are registered), three or four sequences with several collisions
  dup_lengths       the length relation of the pair (equal, shorter, longer, one residue, empty-ish) with every pair of positions, nucleotide accessions (letters dropped from the sequence)
  dup_options       the option families (matrix, task, -seg, masking, -max_target_seqs, -qcov_hsp_perc, -culling_limit, -subject_besthit, -query_loc, ...) with a shared identifier
  dup_near          identifiers that LOOK alike but are not the same (other version, type, chain, number, database): no sequence is replaced
  dup_errors        the error iteration (titles with entities, empty titles, local / gi / pdb labels) and the refusals of the program
EXCLUDED cases (counted in the last line of the output, per group; the generator draws more cases until a group holds 320 that remain):
  unstable   the report changes when an UNRELATED sequence moves the heap of the program (a junk subject in front of / behind the subjects, a junk query in front of / behind the queries, longer titles of the subjects / of the queries): the
             object manager orders equal handles by the ADDRESS of the object that holds them (seq_id_handle.hpp, `CSeq_id_Handle::operator<` compares the Info pointers), so which of several equal sequences a report names is a fact of one
             allocation history, not of the input
An alignment that runs past the end of the sequence the report shows for the subject (`Hsp_hit-to` above `Hit_len`) is NOT excluded: the report compares the two rows as strings, the subject row being the displayed residues padded with gaps
(measured, WP114j), and a heap-dependent one is caught by the same perturbation filter as any other case.
Output files: those of generate_blastp_more_oracle.py with the extra column `hit_len` (`Hit_len`) in the HSP rows and the `Iteration_message` as the fourth field of an iteration.
The generator REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_blastp_duplicate_oracle.py OUT.tsv.gz [cases-per-group] [seed] [group,group,...]      (needs BLAST+ 2.12.0; OUT is a relative path without `..`)"""
import gzip
import importlib.util
import json
import os
import random
import re
import string
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("more", os.path.join(HERE, "generate_blastp_more_oracle.py"))
more = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(more)

GROUPS = ["dup_qs", "dup_ss", "dup_qq_subject", "dup_qq_db", "dup_db_ordid", "dup_text_forms", "dup_other_forms", "dup_chains", "dup_lengths", "dup_options", "dup_near", "dup_errors"]
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_FREQ = "LLLLLLLLLAAAAAAAGGGGGGGVVVVVVVEEEEEEESSSSSSIIIIIKKKKKKRRRRRDDDDDTTTTTPPPPPNNNNQQQQFFFFYYYMMHHCW"
WORDS = ["kinase", "protein", "putative", "hypothetical", "transporter", "binding", "domain", "receptor", "chain", "factor", "alpha", "beta"]
TEXT_TAGS = ["gb", "emb", "dbj", "tpg", "tpe", "tpd", "ref", "sp", "tr", "gpp", "nat"]
NAME_TAGS = ["pir", "prf"]
# accessions of the shapes the object manager packs (prefix of up to 4 characters + 2 - 12 digits) and of those it does not, protein and nucleotide table rows
ACCESSIONS = ["ZZZZZ12345", "QWERT00123", "ZZZZZZ123456", "P12345", "Q9XYZ1", "NP_000123", "XP_001234567", "CAA12345", "AAA12345", "AB123456", "AF012345", "U12345", "NM_000123", "BK012345", "A00012", "AB0000012", "AB000012",
              "ZZ123456", "Z99999", "BN000123", "AJ234567", "NA_000123", "WP_000123456", "1ABC", "X12345"]


def rand_seq(r, n):
    return "".join(r.choice(AA_FREQ) for _ in range(n))


def mutate(r, s, rate, indel=0.05):
    out = []
    for ch in s:
        x = r.random()
        if x < rate:
            out.append(r.choice(AA))
        elif x < rate + indel / 2:
            continue
        elif x < rate + indel:
            out.append(ch)
            out.append(r.choice(AA))
        else:
            out.append(ch)
    return "".join(out) or s[:1]


def resize(r, s, mode):
    """the second sequence of a pair: mode equal (a mutated copy of the same length), shorter, longer, same (identical residues), one (one residue shorter / longer than the first)"""
    if mode == "same":
        return s
    if mode == "equal":
        t = list(s)
        for k in range(len(t)):
            if r.random() < 0.15:
                t[k] = r.choice(AA)
        return "".join(t)
    if mode == "shorter":
        return s[:max(12, int(len(s) * r.uniform(0.55, 0.97)))]
    if mode == "longer":
        return s + rand_seq(r, r.randint(3, 45))
    if mode == "shorter1":
        return s[:-1]
    if mode == "longer1":
        return s + r.choice(AA)
    return s


def title(r, i):
    return " " + " ".join(r.sample(WORDS, r.randint(1, 3))) + " %d" % i if r.random() < 0.85 else ""


def case_of(r, w):
    return r.choice([w.lower(), w.upper(), w.swapcase()])


# ---------------------------------------------------------------------------------------------------------
# identifiers: a spec is a dict, render(spec) the defline word, variant(r, spec) another spec of the same family
def text_spec(r, tag=None):
    tag = tag or r.choice(TEXT_TAGS + NAME_TAGS * 0)
    acc = r.choice(ACCESSIONS)
    return {"k": "text", "tag": tag, "acc": acc, "ver": r.choice([0, 1, 1, 2]), "name": r.choice(["", "", "NM%d" % r.randint(1, 99)])}


def other_spec(r):
    k = r.choice(["local", "local", "gi", "bbs", "bbm", "gnl", "pdb", "patent", "pir", "prf"])
    if k == "local":
        return {"k": k, "v": r.choice(["seq%d" % r.randint(1, 99), "Loc_X%d" % r.randint(1, 9), "7", "12", "a.b", "q1"]), "tag": r.choice(["lcl", "lcl", ""])}
    if k in ("gi", "bbs", "bbm"):
        return {"k": k, "n": r.choice([5, 17, 123456, 2147483647]), "pad": 0, "alias": r.random() < 0.3}
    if k == "gnl":
        return {"k": k, "db": r.choice(["dbx", "TRACE", "ti"]), "tagv": r.choice(["a1", "77", "X-7", "b"])}
    if k == "pdb":
        return {"k": k, "mol": r.choice(["1ABC", "2xyz", "3A4B"]), "chain": r.choice(["A", "B", "a", "AA", ""]), "short": r.random() < 0.3}
    if k == "patent":
        return {"k": k, "tag": r.choice(["pat", "pgp"]), "country": r.choice(["US", "EP", "us"]), "num": r.choice(["123456", "RE12", "5000"]), "seq": r.choice([1, 4, 0])}
    return {"k": k, "name": r.choice(["AB123", "S12345", "nmx"])}


def render(s):
    k = s["k"]
    if k == "text":
        v = "." + str(s["ver"]) if s["ver"] else ""
        return "%s|%s%s|%s" % (s["tag"], s["acc"], v, s["name"])
    if k == "local":
        return (s["tag"] + "|" if s["tag"] else "") + s["v"]
    if k in ("gi", "bbs", "bbm"):
        tag = ("gibbsq" if s.get("alias") else "bbs") if k == "bbs" else k
        return "%s|%s%d" % (tag, "0" * s["pad"], s["n"])
    if k == "gnl":
        return "gnl|%s|%s" % (s["db"], s["tagv"])
    if k == "pdb":
        return "%s_%s" % (s["mol"], s["chain"]) if s["short"] and s["chain"] else "pdb|%s|%s" % (s["mol"], s["chain"])
    if k == "patent":
        return "%s|%s|%s|%d" % (s["tag"], s["country"], s["num"], s["seq"])
    return "%s||%s" % (s["k"], s["name"])  # pir / prf


def variant(r, s, near=False):
    """another spec of the family of s: the same identifier in another spelling (or, with near, one that differs in a field)"""
    s = dict(s)
    k = s["k"]
    ops = []
    if k == "text":
        ops = ["same", "case", "ver_none", "ver_other", "name_add", "name_drop", "tag_same_tree", "tag_other", "acc_next", "name_other", "both"]
        op = r.choice(ops)
        if near:
            op = r.choice(["ver_other", "tag_other", "acc_next", "name_other", "acc_next"])
        if op == "case":
            s["acc"] = r.choice([s["acc"].lower(), s["acc"].swapcase()])
        elif op == "ver_none":
            s["ver"] = 0
        elif op == "ver_other":
            s["ver"] = s["ver"] + 1 if s["ver"] else 1
        elif op == "name_add":
            s["name"] = s["name"] or "NMX"
        elif op == "name_drop":
            s["name"] = ""
        elif op == "name_other":
            s["name"] = (s["name"] or "N") + "Z"
        elif op == "tag_same_tree":
            s["tag"] = r.choice(["gb", "emb", "dbj"])
        elif op == "tag_other":
            s["tag"] = r.choice([t for t in TEXT_TAGS if t != s["tag"]])
        elif op == "acc_next":
            digits = len(s["acc"]) - len(s["acc"].rstrip("0123456789"))
            if digits:
                body = s["acc"][:-digits]
                s["acc"] = body + "%0*d" % (digits, (int(s["acc"][-digits:]) + 1) % (10 ** digits))
            else:
                s["acc"] += "1"
        elif op == "both":
            s["tag"] = r.choice(TEXT_TAGS)
            s["ver"] = r.choice([0, s["ver"]])
            s["acc"] = s["acc"].lower()
        return s
    if k == "local":
        op = r.choice(["same", "case", "tag", "tag", "pad"]) if not near else r.choice(["other", "pad", "other"])
        if op == "case":
            s["v"] = s["v"].swapcase()
        elif op == "tag":
            s["tag"] = "" if s["tag"] else "lcl"
        elif op == "pad":
            s["v"] = "0" + s["v"] if s["v"].isdigit() else s["v"] + "0"
        elif op == "other":
            s["v"] = s["v"] + "x"
        return s
    if k in ("gi", "bbs", "bbm"):
        op = r.choice(["same", "pad", "alias", "kind"]) if not near else r.choice(["next", "kind", "next"])
        if op == "pad":
            s["pad"] = r.randint(1, 3)
        elif op == "alias" and k == "bbs":
            s["alias"] = not s.get("alias", False)
        elif op == "next":
            s["n"] += 1
        elif op == "kind":
            s["k"] = r.choice([x for x in ("gi", "bbs", "bbm") if x != k])
        return s
    if k == "gnl":
        op = r.choice(["same", "case", "int", "pad"]) if not near else r.choice(["db", "tag", "tag"])
        if op == "case":
            s["db"] = s["db"].swapcase()
            s["tagv"] = s["tagv"].swapcase()
        elif op == "int" and s["tagv"].isdigit():
            s["tagv"] = "0" + s["tagv"]
        elif op == "db":
            s["db"] = s["db"] + "2"
        elif op == "tag":
            s["tagv"] = s["tagv"] + "9"
        return s
    if k == "pdb":
        op = r.choice(["same", "short", "mol_case", "chain_case", "long"]) if not near else r.choice(["chain", "mol", "chain"])
        if op == "short":
            s["short"] = True
        elif op == "long":
            s["short"] = False
        elif op == "mol_case":
            s["mol"] = s["mol"].swapcase()
        elif op == "chain_case":
            s["chain"] = s["chain"].swapcase()
        elif op == "chain":
            s["chain"] = "Z" if s["chain"] != "Z" else "Y"
        elif op == "mol":
            s["mol"] = "9" + s["mol"][1:]
        return s
    if k == "patent":
        op = r.choice(["same", "tag", "case"]) if not near else r.choice(["seq", "num", "country"])
        if op == "tag":
            s["tag"] = "pgp" if s["tag"] == "pat" else "pat"
        elif op == "case":
            s["country"] = s["country"].swapcase()
        elif op == "seq":
            s["seq"] += 1
        elif op == "num":
            s["num"] += "1"
        elif op == "country":
            s["country"] = "JP"
        return s
    if near:
        s["name"] += "7"
    elif r.random() < 0.5:
        s["name"] = s["name"].lower()
    return s


def chain_word(r, specs):
    return "|".join(render(x) for x in specs)


def any_spec(r, group):
    if group in ("dup_other_forms",):
        return other_spec(r)
    if group in ("dup_text_forms", "dup_near"):
        return text_spec(r) if r.random() < 0.8 else other_spec(r)
    return text_spec(r) if r.random() < 0.55 else other_spec(r)


# ---------------------------------------------------------------------------------------------------------
def pick_options(r, group):
    o = {"comp_based_stats": r.choice([0, 0, 2, 2, 1, 3]), "evalue": None, "parse_deflines": True}
    if group != "dup_options":
        if r.random() < 0.15:
            o["evalue"] = r.choice([1, 100, 1000])
        return o
    for _ in range(r.randint(1, 3)):
        k = r.choice(["matrix", "task", "seg", "lcase", "max_target", "qcov", "culling", "besthit", "loc", "gaps", "max_hsps", "word", "ungapped", "threshold", "evalue", "sw", "soft", "dbsize"])
        if k == "matrix":
            m = r.choice(["BLOSUM45", "BLOSUM50", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250"])
            o["matrix"] = m
            o["gapopen"], o["gapextend"] = r.choice(more.MATRIX_GAPS.get(m, more.BLOSUM62_GAPS))
        elif k == "task":
            o["task"] = r.choice(["blastp-short", "blastp-fast", "blastp"])
        elif k == "seg":
            o["seg"] = "yes"
        elif k == "lcase":
            o["lcase_masking"] = True
        elif k == "max_target":
            o["max_target_seqs"] = r.choice([1, 2, 3, 5])
        elif k == "qcov":
            o["qcov_hsp_perc"] = r.choice([10, 30, 50, 80, 95])
        elif k == "culling":
            o["culling_limit"] = r.choice([1, 2, 3])
        elif k == "besthit":
            o["subject_besthit"] = True
        elif k == "loc":
            a = r.randint(1, 30)
            o["query_loc"] = "%d-%d" % (a, a + r.randint(10, 120))
        elif k == "gaps":
            o["gapopen"], o["gapextend"] = r.choice([(11, 1), (9, 2), (10, 2), (13, 1)])
        elif k == "max_hsps":
            o["max_hsps"] = r.choice([1, 2, 3])
        elif k == "word":
            o["word_size"] = r.choice([2, 3, 4, 5, 6])
        elif k == "ungapped":
            o["ungapped"] = True
            o["comp_based_stats"] = 0
            o["use_sw_tback"] = None
        elif k == "threshold":
            o["threshold"] = r.choice([9, 11, 13, 16, 20])
        elif k == "evalue":
            o["evalue"] = r.choice([1e-3, 1, 100, 1000])
        elif k == "sw":
            if not o.get("ungapped"):
                o["use_sw_tback"] = True
        elif k == "soft":
            o["soft_masking"] = r.choice(["true", "false"])
        elif k == "dbsize":
            o["dbsize"] = r.choice([1000, 100000])
    if o.get("subject_besthit") and o.get("qcov_hsp_perc"):
        o["subject_besthit"] = None  # -qcov_hsp_perc with -subject_besthit reads freed memory in the program (F501)
    if o.get("culling_limit") and (o.get("subject_besthit") or o.get("use_sw_tback")):
        o["culling_limit"] = None
    if o.get("ungapped") and o.get("use_sw_tback"):
        o["use_sw_tback"] = None
    return o


GROUP_PLAN = {
    # group: (mode, edge kinds (qs, ss, qq), lengths)
    "dup_qs": ("subject", ["qs"]),
    "dup_ss": ("subject", ["ss"]),
    "dup_qq_subject": ("subject", ["qq"]),
    "dup_qq_db": ("db", ["qq"]),
    "dup_db_ordid": ("db", ["ordid"]),
    "dup_text_forms": ("any", ["qs", "qq", "ss"]),
    "dup_other_forms": ("any", ["qs", "qq", "ss"]),
    "dup_chains": ("any", ["qs", "qq", "ss", "multi"]),
    "dup_lengths": ("any", ["qs", "qq", "ss"]),
    "dup_options": ("any", ["qs", "qq", "ss"]),
    "dup_near": ("any", ["qs", "qq", "ss"]),
    "dup_errors": ("any", ["qq", "qq", "qs", "ss"]),
}


def make_dup_run(r, group, i):
    mode_p, edges = GROUP_PLAN[group]
    mode = mode_p if mode_p != "any" else ("db" if r.random() < 0.25 else "subject")
    o = pick_options(r, group)
    edge = r.choice(edges)
    if mode == "db" and edge in ("ss", "qs"):
        edge = "qq"
    if edge == "ordid" and mode != "db":
        mode = "db"
    nq = {"qs": r.choice([1, 2, 3]), "ss": r.choice([1, 2]), "qq": r.choice([2, 2, 3]), "ordid": r.choice([1, 2, 3]), "multi": r.choice([3, 4])}[edge]
    ns = {"qs": r.choice([2, 3, 4]), "ss": r.choice([2, 3, 4]), "qq": r.choice([2, 3]), "ordid": r.choice([2, 3, 4]), "multi": r.choice([2, 3])}[edge]
    base = rand_seq(r, r.randint(45, 200))
    qseqs = [mutate(r, base, r.uniform(0.0, 0.3)) for _ in range(nq)]
    sseqs = [mutate(r, base, r.uniform(0.05, 0.4)) for _ in range(ns)]
    # the specs: every sequence its own identifier, then the collisions
    near = group == "dup_near"
    specs_q = [any_spec(r, group) for _ in range(nq)]
    specs_s = [any_spec(r, group) for _ in range(ns)]
    # make the own identifiers distinct (a random collision is the plan's business)
    seen = set()
    for lst in (specs_q, specs_s):
        for n, sp in enumerate(lst):
            for _ in range(20):
                if render(sp).lower() not in seen:
                    break
                sp = any_spec(r, group)
            seen.add(render(sp).lower())
            lst[n] = sp
    words_q = [render(x) for x in specs_q]
    words_s = [render(x) for x in specs_s]
    rel_pool = {"dup_lengths": ["equal", "same", "shorter", "longer", "shorter1", "longer1"], "dup_errors": ["longer", "longer", "longer1", "shorter", "equal"]}.get(group, ["equal", "equal", "same", "shorter", "shorter", "longer", "shorter1"])
    rel = r.choice(rel_pool)

    def pair_chain(first_spec):
        # a defline of a chain: the first identifier in front (gi / gb) or behind the shared one
        if group == "dup_chains" or r.random() < 0.08:
            other = any_spec(r, "dup_text_forms")
            return [first_spec, other] if r.random() < 0.5 else [other, first_spec]
        return [first_spec]

    if edge == "qs":
        a, b = r.randrange(nq), r.randrange(ns)
        v = variant(r, specs_q[a], near)
        words_s[b] = chain_word(r, pair_chain(v)) if group == "dup_chains" else render(v)
        sseqs[b] = resize(r, qseqs[a], rel) if r.random() < 0.7 else sseqs[b]
    elif edge == "ss":
        ns = max(ns, 2)
        a, b = sorted(r.sample(range(ns), 2))
        v = variant(r, specs_s[a], near)
        words_s[b] = chain_word(r, pair_chain(v)) if group == "dup_chains" else render(v)
        sseqs[b] = resize(r, sseqs[a], rel)
    elif edge == "qq":
        nq = max(nq, 2)
        a, b = sorted(r.sample(range(nq), 2))
        v = variant(r, specs_q[a], near)
        words_q[b] = chain_word(r, pair_chain(v)) if group == "dup_chains" else render(v)
        qseqs[b] = resize(r, qseqs[a], rel)
    elif edge == "ordid":
        k = r.randrange(ns)
        words_q[0] = "gnl|BL_ORD_ID|%d" % k if r.random() < 0.8 else r.choice(["GNL|bl_ord_id|%d" % k, "gnl|BL_ORD_ID|0%d" % k, "gnl|BL_ORD_ID|%d" % (k + ns)])
        if nq > 1 and r.random() < 0.5:
            words_q[1] = r.choice([words_q[0], words_q[0].upper()])
            qseqs[1] = resize(r, qseqs[0], rel)
    else:  # multi: several collisions, chains
        allw = [(True, n) for n in range(nq)] + [(False, n) for n in range(ns)]
        for _ in range(r.randint(1, 3)):
            (qa, ia), (qb, ib) = sorted(r.sample(allw, 2), key=lambda x: allw.index(x))
            src = (specs_q if qa else specs_s)[ia]
            v = variant(r, src, near)
            w = chain_word(r, pair_chain(v))
            if qb:
                words_q[ib] = w
                qseqs[ib] = resize(r, (qseqs if qa else sseqs)[ia], r.choice(rel_pool))
            else:
                words_s[ib] = w
                sseqs[ib] = resize(r, (qseqs if qa else sseqs)[ia], r.choice(rel_pool))
    if group in ("dup_text_forms", "dup_other_forms", "dup_lengths") and r.random() < 0.3:
        # a third sequence with the same identifier
        if edge in ("qq",) and nq >= 3:
            words_q[2] = words_q[1]
            qseqs[2] = resize(r, qseqs[r.randrange(2)], r.choice(rel_pool))
        elif edge == "ss" and ns >= 3:
            words_s[2] = words_s[1]
            sseqs[2] = resize(r, sseqs[r.randrange(2)], r.choice(rel_pool))
    q_tit = [title(r, n + 1) for n in range(nq)]
    s_tit = [title(r, n + 101) for n in range(ns)]
    if group == "dup_errors" and r.random() < 0.6:
        q_tit = [r.choice(["", " a &amp; b", " x &lt;y&gt;", " TPA: spare part", " caf&eacute;", " one two", "  spaced   out ", " ends;", " [org=x] t"]) if True else t for t in q_tit]
    queries = [(w + t, s) for w, t, s in zip(words_q, q_tit, qseqs)]
    subjects = [(w + t, s) for w, t, s in zip(words_s, s_tit, sseqs)]
    if mode == "db":
        subjects = [(w + t, s) for w, t, s in zip(words_s, s_tit, sseqs)]
    if o.get("query_loc") or o.get("lcase_masking"):
        queries = [(d, s[:5].lower() + s[5:] if o.get("lcase_masking") and r.random() < 0.6 else s) for d, s in queries]
    return group, o, queries, subjects, mode


# ---------------------------------------------------------------------------------------------------------
class _Out:
    def __init__(self, cp):
        self.returncode = cp.returncode
        self.stdout = cp.stdout.decode("latin-1")
        self.stderr = cp.stderr.decode("latin-1")


def run_blastp(d, queries, subjects, o, mode):
    with open(os.path.join(d, "q.fa"), "wb") as f:
        for dl, s in queries:
            f.write((">%s\n%s\n" % (dl, s)).encode("latin-1"))
    with open(os.path.join(d, "db.fa"), "wb") as f:
        for dl, s in subjects:
            f.write((">%s\n%s\n" % (dl, s)).encode("latin-1"))
    cmd = ["blastp", "-query", os.path.join(d, "q.fa"), "-outfmt", "5", "-num_threads", "1"]
    if mode == "subject":
        cmd += ["-subject", os.path.join(d, "db.fa")]
    else:
        mk = subprocess.run(["makeblastdb", "-in", os.path.join(d, "db.fa"), "-dbtype", "prot", "-out", os.path.join(d, "db")], capture_output=True)
        if mk.returncode != 0:
            return None, "makeblastdb: " + mk.stderr.decode("latin-1").strip().replace("\n", " ").replace(d, "<dir>")
        cmd += ["-db", os.path.join(d, "db")]
    cmd += more.option_args(o)
    out = subprocess.run(cmd, capture_output=True, timeout=600)
    return _Out(out), " ".join(cmd[1:])


def escape(x):
    return x.replace("\\", "\\\\").replace("\t", "\\t").replace("\n", "\\n").replace("\r", "\\r")


def parse(out, d):
    if out.returncode != 0:
        text = out.stderr.strip().replace("\n", " ").replace("\t", " ").replace(d, "<dir>")
        return "refused", text or "exit code %d without a message" % out.returncode, [], [], {}
    if "Failed s_BlastXMLAddIteration" in out.stderr and "CUtf8" in out.stderr:
        return "refused", "XML writer: Failed to convert symbol to requested encoding", [], [], {}
    root = more.ET.fromstring(out.stdout.replace("\r", "&#13;"))
    rows, iters, stats = [], [], {}
    for qi, it in enumerate(root.iter("Iteration")):
        iters.append([it.findtext("Iteration_query-ID"), it.findtext("Iteration_query-def"), it.findtext("Iteration_query-len"), it.findtext("Iteration_message") or ""])
        for hit in it.iter("Hit"):
            hid, hdef, hacc = hit.findtext("Hit_id") or "", hit.findtext("Hit_def") or "", hit.findtext("Hit_accession") or ""
            for h in hit.iter("Hsp"):
                rows.append([str(qi), escape(hid), escape(hdef), escape(hacc), h.findtext("Hsp_query-from"), h.findtext("Hsp_query-to"), h.findtext("Hsp_hit-from"), h.findtext("Hsp_hit-to"), h.findtext("Hsp_score"),
                             h.findtext("Hsp_bit-score"), h.findtext("Hsp_evalue"), h.findtext("Hsp_identity"), h.findtext("Hsp_positive"), h.findtext("Hsp_align-len"), hit.findtext("Hit_len")])
        if qi == 0:
            s = it.find(".//Statistics")
            if s is not None:
                for tag in ("db-num", "db-len", "hsp-len", "eff-space", "kappa", "lambda", "entropy"):
                    stats[tag] = s.findtext("Statistics_" + tag) or ""
    return "ok", "", rows, iters, stats


JUNK_ID = "lcl|zjunk"
TITLE_PAD = " zjunktitle zjunktitle zjunktitle"


def junk_seq(salt):
    r = random.Random("junk-%d" % salt)
    return "".join(r.choice(AA_FREQ) for _ in range(300))


def perturbations(mode):
    """the runs that move every object of the program in the heap: a junk subject behind / in front of the subjects, a junk query behind / in front of the queries (the program orders equal handles by the ADDRESS of the
    object that holds them, so the identifier a duplicate resolves to can change with an unrelated sequence: such a case is not an oracle of the report, only of one allocation history)"""
    out = [("subject_end", 0, 0), ("query_end", 0, 0), ("query_start", 1, 0), ("subject_titles", 0, 0), ("query_titles", 0, 0), ("each_titles", 0, 0), ("random1_titles", 0, 0), ("random2_titles", 0, 0), ("random3_titles", 0, 0), ("random4_titles", 0, 0), ("random5_titles", 0, 0), ("random6_titles", 0, 0), ("subjects_end5", 0, 0), ("queries_end3", 0, 0), ("queries_start3", 3, 0)]
    if mode == "subject":
        out.extend([("subject_start", 0, 1), ("subjects_start5", 0, 5)])
    return out


def _apply(name, queries, subjects):
    if name == "subject_end":
        return queries, subjects + [(JUNK_ID + "_s", junk_seq(1))]
    if name == "subject_start":
        return queries, [(JUNK_ID + "_s", junk_seq(1))] + subjects
    if name == "subject_titles":
        return queries, [(d + TITLE_PAD if " " in d else d, x) for d, x in subjects]
    if name == "query_titles":
        return [(d + TITLE_PAD if " " in d else d, x) for d, x in queries], subjects
    if name == "each_titles":
        # every sequence a title of another length: the program's allocations move one by one (several junk sequences in a row change the heap in other steps than one)
        return ([(d + TITLE_PAD * (1 + 3 * k % 5) if " " in d else d, x) for k, (d, x) in enumerate(queries)],
                [(d + TITLE_PAD * (1 + 2 * k % 5) if " " in d else d, x) for k, (d, x) in enumerate(subjects)])
    if name.startswith("random"):
        # the titles of all sequences get a random number of extra words (a fixed sequence per pattern): the allocations of the program move by unequal steps
        r = random.Random("pad-" + name)
        sizes = [0, 1, 3, 6, 13, 21, 40, 80, 170, 300]
        return ([(d + " zj" + "u" * r.choice(sizes) if " " in d else d, x) for d, x in queries],
                [(d + " zj" + "u" * r.choice(sizes) if " " in d else d, x) for d, x in subjects])
    if name == "subjects_end5":
        return queries, subjects + [(JUNK_ID + "_s%d" % k, junk_seq(10 + k)) for k in range(5)]
    if name == "subjects_start5":
        return queries, [(JUNK_ID + "_s%d" % k, junk_seq(10 + k)) for k in range(5)] + subjects
    if name == "queries_end3":
        return queries + [(JUNK_ID + "_q%d" % k, junk_seq(20 + k)) for k in range(3)], subjects
    if name == "queries_start3":
        return [(JUNK_ID + "_q%d" % k, junk_seq(20 + k)) for k in range(3)] + queries, subjects
    if name == "query_end":
        return queries + [(JUNK_ID + "_q", junk_seq(2))], subjects
    return [(JUNK_ID + "_q", junk_seq(2))] + queries, subjects


def _unpad(text):
    """a title without the words the perturbations append"""
    return re.sub(r" zju*", "", text.replace(" zjunktitle", ""))


def _display(rows, iters, shift, messages=True):
    """the part of a report that does not depend on the size of the run: a row by the position of its alignment, the identifier / title / accession / lengths / counts it shows, the iteration lines"""
    shown = {}
    for r in rows:
        if "zjunk" in r[1] or "zjunk" in _unpad(r[2]):
            continue
        shown[(int(r[0]) - shift, r[4], r[5], r[6], r[7], r[8])] = (r[1], _unpad(r[2]), r[3], r[11], r[12], r[13], r[14])
    its = [(x[0], _unpad(x[1]), x[2], x[3] if messages else "") for k, x in enumerate(iters) if k >= shift and "zjunk" not in x[0] and "zjunk" not in _unpad(x[1])]
    return shown, its


def is_stable(case, base):
    """True when the report does not change under an unrelated sequence in the run (see perturbations)"""
    group, kind, o, queries, subjects, mode = case
    status, msg, rows, iters = base
    for name, qshift, _ in perturbations(mode):
        q2, s2 = _apply(name, queries, subjects)
        with tempfile.TemporaryDirectory() as d:
            res, cmd = run_blastp(d, q2, s2, o, mode)
            if res is None:
                return False
            st2, msg2, rows2, iters2, _ = parse(res, d)
        if st2 != status:
            return False
        if status != "ok":
            if msg2 != msg:
                return False
            continue
        a, ia = _display(rows, iters, 0, not name.endswith("_titles"))
        b, ib = _display(rows2, iters2, qshift, not name.endswith("_titles"))
        if ia != ib:
            return False
        for key, val in a.items():
            if key in b and b[key] != val:
                return False
        for key, val in b.items():
            if key in a and a[key] != val:
                return False
    return True


def work(i, case):
    """(result, reason): reason is None for a case that goes into the oracle, "unstable" for a report that depends on the heap (see perturbations)"""
    group, kind, o, q, s, mode = case
    res = more.run_case(i, group, kind, o, q, s, mode)
    status = res[7]
    if status == "dbrefused":
        return res, None
    return res, (None if is_stable(case, (status, res[8], res[9], res[10])) else "unstable")


def main():
    args = sys.argv[1:]
    if len(args) < 1:
        raise SystemExit(__doc__)
    out = args[0]
    if os.path.isabs(out) or ".." in out.replace("\\", "/").split("/") or out.startswith("~"):
        raise SystemExit("refused: the output path must be relative to the work directory (no absolute path, no .., no ~)")
    per_group = int(args[1]) if len(args) > 1 else 320
    seed = int(args[2]) if len(args) > 2 else 20261223
    groups = args[3].split(",") if len(args) > 3 else GROUPS
    more.run_blastp = run_blastp
    more.parse = parse
    results = []
    unstable = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        for g in groups:
            r = random.Random("%d-%s" % (seed, g))
            got, i, unstable[g] = 0, 0, 0
            while got < per_group and i < per_group * 12:
                batch = []
                for _ in range(min(32, per_group * 12 - i)):
                    _, o, q, s, mode = make_dup_run(r, g, i)
                    batch.append((g, g, o, q, s, mode))
                    i += 1
                for res, reason in list(ex.map(lambda c: work(0, c), batch)):
                    if reason is None and got < per_group:
                        results.append(res)
                        got += 1
                    elif reason == "unstable":
                        unstable[g] += 1
            if got < per_group:
                raise SystemExit("group %s: only %d stable cases of %d generated" % (g, got, i))
    results = [(n,) + tuple(x[1:]) for n, x in enumerate(results)]
    cases = results
    hsp_lines = ["case\tquery\thit_id\thit_def\thit_accession\tqstart\tqend\tsstart\tsend\tscore\tbits\tevalue\tidentities\tpositives\tlength\thit_len"]
    case_lines = ["case\tgroup\tkind\toptions\tmode\tstatus\tmessage\tdeterministic\tdb_num\tdb_len\thsp_len\teff_space\tkappa\tlambda\tentropy\tqueries\tsubjects\titerations"]
    nondet = refused = dbrefused = 0
    for idx, group, kind, o, queries, subjects, mode, status, msg, rows, iters, st, same in results:
        if same == "0" or same is False:
            nondet += 1
        refused += status == "refused"
        dbrefused += status == "dbrefused"
        case_lines.append("\t".join([str(idx), group, kind, more.format_options(o), mode, status, msg if status != "ok" else "", same if isinstance(same, str) else ("1" if same else "0")]
                                    + [st.get(t, "") for t in ("db-num", "db-len", "hsp-len", "eff-space", "kappa", "lambda", "entropy")]
                                    + [json.dumps(queries, separators=(",", ":")), json.dumps(subjects, separators=(",", ":")), json.dumps(iters, separators=(",", ":"))]))
        for row in rows:
            hsp_lines.append("\t".join([str(idx)] + row))
    d_ = os.path.dirname(out)
    stem, _, rest = os.path.basename(out).partition(".")
    cases_path = os.path.join(d_, stem + "_cases." + rest) if rest else os.path.join(d_, stem + "_cases")
    for path, lines in ((out, hsp_lines), (cases_path, case_lines)):
        with open(path, "wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=9, mtime=0) as gz:
                gz.write(("\n".join(lines) + "\n").encode())
    print("unstable (excluded)", json.dumps(unstable), "cases", len(cases), "hsp rows", len(hsp_lines) - 1, "nondeterministic", nondet, "refused by the program", refused, "database refused by makeblastdb", dbrefused, "->", out, cases_path)


if __name__ == "__main__":
    main()
