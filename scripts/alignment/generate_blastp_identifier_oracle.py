#!/usr/bin/env python3
"""B09 WP114i (F507 ff., WP114h leftover L1) oracle of the sequence identifiers and titles of `blastp -parse_deflines` of the installed BLAST+ 2.12.0.
Every CASE is one run of generate_blastp_more_oracle.py (generated protein queries against generated subjects, a `makeblastdb` database or `-subject` FASTA, `-outfmt 5 -num_threads 1`, the whole case run TWICE
and byte-compared) whose DEFLINES are replaced by deflines of one family; the groups (320 cases each by default; a case has 1 - 4 queries and 1 - 5 subjects, so one group is ~1500 identifiers):
  identifier_bbs / identifier_bbm / identifier_gim / identifier_gibbsq   the numeric identifiers `bbs|N`, `bbm|N`, `gim|N`, `gibbsq|N` alone, in chains, with titles, out of range, negative, not numeric
  identifier_nat                  `nat|ACC.VER|NAME` (named annotation tracks), every omission of version / name / accession
  identifier_pat / identifier_pgp `pat|COUNTRY|NUMBER|SEQNO` and `pgp|COUNTRY|APPLICATION|SEQNO` (patents), bad sequence numbers, missing fields, chains
  identifier_tpg / identifier_tpe / identifier_tpd   third-party identifiers `tpg|ACC.VER|NAME` (the title gets the `TPA: ` marker), accession forms of the table, versions, names, chains
  identifier_classic              `lcl gnl gi gb emb dbj ref sp tr pir prf gpp pdb` with every omission of fields, upper / lower case, dbSNP, patterns of the best-identifier choice
  identifier_chains               chains of two to four identifiers of all types in all orders (the best-identifier rule: Hit_id, label, accession), partial failures, duplicates
  identifier_titles               the title pipeline: TPA prefixes, entities, trailing punctuation, double spaces, commas, parentheses, control characters, `[key=value]` words, empty titles and their defaults
  identifier_ranges               `id:from-to` ranges (a generated local identifier), commas, brackets, long identifiers, the 50 / 30 limits, runs of letters
  identifier_acc_protein / identifier_acc_nucleotide / identifier_acc_refseq / identifier_acc_special / identifier_acc_forms
                                  bare accessions (the accession table): protein, nucleotide and RefSeq prefixes of every measured format, numbers at the special ranges, PDB / Swiss-Prot / PRF / `DB:tag` forms, case, versions
  identifier_refusals             identifiers and titles that the program refuses or reads as something else
The accession table was MEASURED from the program on prefixes of our own (generate_blast_accession_table.py): the oracle draws prefixes of the measured formats at random and from the ranges where the type changes with the
number (WP114j: also at the boundaries of every special range and every prefix range of BlastAccessionSpecials.bin, see specials_from_table). An identifier that two sequences of ONE run share is not drawn here (`uniq`): the
oracle of those runs is generate_blastp_duplicate_oracle.py. A nucleotide identifier drops the letters that are no nucleotide code from the sequence, so the corpus also tests the molecule rule on every case.
Output files and row format are those of generate_blastp_more_oracle.py; the generator REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_blastp_identifier_oracle.py OUT.tsv.gz [cases-per-group] [seed] [group,group,...]      (needs BLAST+ 2.12.0; OUT is a relative path without `..`)"""
import importlib.util
import os
import random
import string
import subprocess
import sys
import tempfile
import types

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("more", os.path.join(HERE, "generate_blastp_more_oracle.py"))
more = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(more)

GROUPS = ["identifier_bbs", "identifier_bbm", "identifier_gim", "identifier_gibbsq", "identifier_nat", "identifier_pat", "identifier_pgp", "identifier_tpg", "identifier_tpe", "identifier_tpd",
          "identifier_classic", "identifier_chains", "identifier_titles", "identifier_ranges", "identifier_acc_protein", "identifier_acc_nucleotide", "identifier_acc_refseq", "identifier_acc_special",
          "identifier_acc_forms", "identifier_refusals"]
A = string.ascii_uppercase
WORDS = ["kinase", "protein", "putative", "hypothetical", "transporter", "binding", "domain", "receptor", "chain", "factor", "alpha", "beta"]
# the formats (letters before the digits, digits) that the program reads as accessions: measured by generate_blast_accession_table.py
FORMATS_NUC = [(1, 5), (2, 6), (2, 8), (2, 10), (4, 8), (4, 9), (4, 10), (5, 7), (6, 9), (6, 10), (6, 11)]
FORMATS_PROT = [(3, 5), (3, 6), (3, 7), (3, 8), (3, 9), (3, 11)]
# prefixes with a number range where the type changes (measured): prefix, digits, numbers at and around the boundaries
SPECIALS = [("CDK", 5, [0, 1, 2601, 2602, 2603, 8087, 8088, 8089, 8090, 12444, 12445, 99999]), ("CDI", 5, [0, 30254, 30255, 40096, 40097, 70254, 70255, 70287, 70288, 70964, 70965, 70967, 70968]),
            ("CEL", 5, [0, 64081, 64082, 71605, 71606, 71607, 73228, 73229, 73230, 78878, 78879]), ("CBF", 5, [0, 69356, 69357, 69358, 69359, 69360, 69361, 69362, 69363, 69398, 69399, 69400]),
            ("DAA", 5, [0, 1, 2, 3, 2109, 2110, 2116, 2117, 34793, 34794, 34795, 34796]), ("LK", 6, [0, 1, 2, 20668, 20669, 937704, 937705, 939125, 939126, 999999]),
            ("HG", 6, [0, 313978, 313979, 314002, 314003, 322957, 322958, 323812, 323813, 986399, 986400]), ("LN", 6, [0, 607840, 607841, 608991, 608992, 714473, 714474, 901210, 901211]),
            ("CAB", 7, [0, 1, 2, 3, 5, 6, 10, 11, 12, 13, 14, 15, 20, 21, 22, 25, 26, 31, 35, 36, 38, 42, 43])]
def specials_from_table():
    """every (prefix, digits) of the shipped accession table with more than one segment (the exhaustive scans of WP114j add many) with the numbers at and around its boundaries, and the first / last prefix of every prefix range"""
    path = os.path.join(HERE, "..", "..", "src", "Seqeron", "Algorithms", "Seqeron.Genomics.Alignment", "BlastAccessionSpecials.bin")
    spec = importlib.util.spec_from_file_location("acc_table", os.path.join(HERE, "generate_blast_accession_table.py"))
    acc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(acc)
    records, ranges = acc.read_bin_full(path)
    done = {(p, d) for p, d, _ in SPECIALS}
    out = []
    for (prefix, digits), segs in sorted(records.items()):
        if len(segs) < 2 or (prefix, digits) in done:
            continue
        numbers = {0, 10 ** digits - 1}
        for start, _ in segs:
            numbers.update(x for x in (start - 1, start, start + 1) if 0 <= x < 10 ** digits)
        numbers = sorted(numbers)
        if len(numbers) > 24:  # the many-segment prefixes: the ends and an even spread
            numbers = [numbers[i * (len(numbers) - 1) // 23] for i in range(24)]
        out.append((prefix, digits, numbers))
    for first, last, digits, _ in ranges:
        mid = 10 ** digits // 2
        out.append((first, digits, [0, 1, mid, 10 ** digits - 1]))
        out.append((last, digits, [0, 1, mid, 10 ** digits - 1]))
    return out


SPECIALS_TABLE = specials_from_table()


REFSEQ_PREFIXES = ["NC", "NM", "NR", "NP", "NG", "NT", "NW", "NZ", "XM", "XR", "XP", "YP", "AP", "WP", "NS", "AC", "NF", "NB"]
SEQ_EXTRA_BANK = {"nuc": "ACGTACGTAC"}


ST = {"n": 0, "bad_at": -1}


def is_bad():
    """the one deflines of a case that may be refused or odd (a refused identifier refuses the whole run: the others of the case are valid)"""
    return ST["n"] == ST["bad_at"]


def title(r, allow_empty=True):
    if allow_empty and r.random() < 0.3:
        return ""
    return " " + " ".join(r.sample(WORDS, r.randint(1, 3)))


def num(r, big=False):
    return r.choice([1, 7, 12, 99, 4321, 65535, 123456, 2147483647, 2147483646]) if r.random() < 0.3 else r.randint(1, 2147483647 if big else 99999999)


def ver(r):
    return r.choice(["", "", ".1", ".1", ".2", ".3", ".12", ".99"])


def alnum(r, n, pool=A + string.digits):
    return "".join(r.choice(pool) for _ in range(n))


def name(r):
    return r.choice(["", "", alnum(r, r.randint(2, 8)), "NAME_%d" % r.randint(1, 99), "p%d" % r.randint(1, 500)])


def acc_any(r):
    """an accession of any form (the type is decided by the table when the tag is a bare word; with a tag it is the text)"""
    k = r.random()
    if k < 0.35:
        return alnum(r, r.randint(1, 3), A) + "%0*d" % (r.choice([5, 6, 8]), r.randint(0, 99999))
    if k < 0.5:
        return r.choice(REFSEQ_PREFIXES) + "_" + "%06d" % r.randint(0, 999999)
    if k < 0.7:
        return alnum(r, r.randint(4, 10))
    return r.choice(["BK000011", "AB123456", "CAA12345", "NA_000123", "P12345", "Q9XYZ1", "AF111111", "M12345", "U00096", "BN000011", "LK000011", "NP_000001"])


def local_id(r, idx):
    return r.choice(["lcl|", "", ""]) + "loc%d_%s" % (idx, alnum(r, 3, string.ascii_lowercase))


def id_keys(defline):
    """the identifiers a defline can share with another one: the identifier word (case-insensitive) and every `tag|number` pair of it (gi|7 equals gi|007, bbs|1 equals gibbsq|1)"""
    full = defline.split(" ", 1)[0].split("\t", 1)[0].lower()
    word = full.split(":", 1)[0]
    keys = {word}
    if "[" in word:
        keys.add(word.split("[", 1)[0])  # `a[x=1]` and `a[y` are both the identifier a
    fields = full.replace(":", "|").split("|")
    for k in range(len(fields) - 1):
        if fields[k] == "lcl":
            keys.add(fields[k + 1])  # lcl|t1 is the identifier t1
        if fields[k + 1].isdigit() and fields[k] != "gim":  # gim identifiers are no Bioseq identifiers: equal ones never collide
            tag = {"gibbsq": "bbs"}.get(fields[k], fields[k])
            keys.add("%s|%d" % (tag, int(fields[k + 1])))
    # the object manager resolves a text identifier by its accession (case-insensitive, version and identifier type ignored): `ref|NP_1.9|` and `sp|NP_1|` are one sequence for it
    for f in fields:
        if len(f) >= 4 and any(ch.isdigit() for ch in f) and f.isascii():
            keys.add("acc:" + f.upper().split(".")[0])
            if f[0].isdigit() and f.isalnum():
                keys.add("acc:" + f.upper()[:4])  # pdb|2xyz| and pdb|2xyzA are one structure
    return keys


def uniq(used, r, make):
    """a defline of `make` whose identifiers do not occur in the deflines before it: the program resolves a sequence by its identifier, so a repeated identifier makes it print another sequence (not a property of the identifier grammar)"""
    for _ in range(200):
        x = make()
        keys = id_keys(x)
        if not (keys & used):
            used.update(keys)
            return x
    x = make()
    used.update(id_keys(x))
    return x


def fields_for(r, tag, group):
    """the text after `tag|` of one identifier (a few of them refused / odd on purpose)"""
    bad = is_bad()
    if tag in ("bbs", "bbm", "gim", "gibbsq"):
        if bad:
            return r.choice(["-5", "x", "", "2147483648", "99999999999", "1.5", "+5", " 7", "0x10", "1e3"])
        return r.choice(["%d" % num(r), "%d" % num(r), "%d" % num(r), "007", "0", "%d" % r.randint(1, 20)])
    if tag in ("pat", "pgp"):
        country = r.choice(["US", "EP", "JP", "WO", "GB", "us", "Ep", "DE", "FR"])
        number = r.choice(["%d" % r.randint(1, 9999999), "%d" % r.randint(1, 99999), "RE%d" % r.randint(1, 999), "A%d" % r.randint(1, 99), "5000"])
        seq = r.choice(["%d" % r.randint(0, 999), "%d" % r.randint(1, 20), "1", "0"])
        if bad:
            return r.choice(["%s|%s|-1" % (country, number), "%s|%s|x" % (country, number), "%s|%s" % (country, number), "%s|%s|" % (country, number), "%s||%s" % (country, seq), "%s|%s|99999999999" % (country, number),
                             "|%s|%s" % (number, seq), "%s|%s|1|1" % (country, number)])
        return "%s|%s|%s" % (country, number, seq)
    if tag in ("tpg", "tpe", "tpd", "nat", "gb", "emb", "dbj", "ref", "gpp", "sp", "tr", "pir", "prf"):
        pfx = {"tpg": "BK", "tpe": "BN", "tpd": "BR", "nat": "NA_", "gb": "AF", "emb": "AJ", "dbj": "AB", "ref": "NP_", "gpp": "GPP", "sp": "P", "tr": "A0A", "pir": "S", "prf": "PRF"}[tag]
        k = r.random()
        if k < 0.45:
            a = acc_any(r)
        elif k < 0.45 + (0.3 if tag in ("tpg", "tpe", "tpd") else 0.1):  # the number ranges where the molecule flag of the accession changes (the tpe flag changes inside one EMBL range)
            sp_prefix, sp_digits, sp_n = pick_special(r)
            a = sp_prefix + "%0*d" % (sp_digits, sp_n)
        else:
            a = pfx + "%0*d" % (r.choice([5, 6, 6, 8]), r.randint(0, 999999))
        if tag in ("pir", "prf"):
            return a + "|" + name(r)
        if bad:
            return r.choice([a + ".0|", a + ".x|n", a + ".|n", "|", "||", a + ".-1|n", a + ".1.2|n", "|" + name(r) + "x", a + ".1|" + "n" * 3 + "|extra", ".1|n", a + ".00001|n", a + ".2147483648|n"])
        n = name(r)
        return a + ver(r) + ("|" + n if n or r.random() < 0.5 else "|")
    return alnum(r, 5)


def one_id(r, tag, group):
    return tag + "|" + fields_for(r, tag, group)


# ---------------------------------------------------------------------------------------------------------
def deflines_for(r, group, n, used):
    """n deflines of the group (the first n_q are queries, the rest subjects; every identifier unique)"""
    out = []
    for i in range(n):
        ST["n"] += 1
        out.append(uniq(used, r, lambda: make_defline(r, group, i)))
    return out


TYPE_TAG = {"identifier_bbs": "bbs", "identifier_bbm": "bbm", "identifier_gim": "gim", "identifier_gibbsq": "gibbsq", "identifier_nat": "nat", "identifier_pat": "pat", "identifier_pgp": "pgp",
            "identifier_tpg": "tpg", "identifier_tpe": "tpe", "identifier_tpd": "tpd"}
CLASSIC_TAGS = ["lcl", "gnl", "gi", "gb", "emb", "dbj", "ref", "sp", "tr", "pir", "prf", "gpp", "pdb", "bbs", "bbm", "gim", "nat", "pat", "pgp", "tpg", "tpe", "tpd"]


def make_one(r, tag):
    if tag == "lcl":
        return "lcl|" + r.choice(["a", "x1", "seq%d" % r.randint(1, 999), "007", "A-b_c", "x.y", "q:z", "a%b", "1"]) + "_%d" % r.randint(1, 99999)
    if tag == "gnl":
        return "gnl|" + r.choice(["dbx", "TRACE", "SRA", "ti", "BankIt", "NCBIFILE", "dbSNP", "taxon", "TI", "ENSEMBL", "WGS", "TRACE_ASSM", "TR_ASSM_CH"]) + "|" + r.choice(["x%d" % r.randint(1, 9999), "%d" % r.randint(1, 9999), "007", "id-%d" % r.randint(1, 9)]) if not is_bad() else "gnl|dbx|a|b"
    if tag == "gi":
        return "gi|" + r.choice(["%d" % r.randint(1, 99999999), "007", "0", "%d" % r.randint(1, 9), "9223372036854775807", "4294967296"]) if not is_bad() else "gi|" + r.choice(["9223372036854775808", "-1", "x", "", "1.5"])
    if tag == "pdb":
        mol = r.choice(["1ABC", "2xyz", "3A4B", "1abc", "9ZZ9"] if not is_bad() else ["1AB", "12345", "1ABCD", "1A"])
        chain = r.choice(["A", "B", "a", "", " ", "AA", "1"] if not is_bad() else ["|", "AB|C", "A"])
        return "pdb|%s|%s" % (mol, chain) if r.random() < 0.9 else "pdb|%s%s%s" % (mol, r.choice(["_", "-", "|", ""]), chain)
    return one_id(r, tag, "classic")


def make_defline(r, group, i):
    if group in TYPE_TAG:
        tag = TYPE_TAG[group]
        k = r.random()
        main = one_id(r, tag, group)
        if tag == "gim":
            # the program resolves the sequence by the best-ranked identifier and cannot resolve gim: a gim identifier is answered only behind (or beside) an identifier of a better rank; alone / first it is refused (a tenth of the cases)
            if k < 0.08:
                ids = main
            elif k < 0.5:
                ids = make_one(r, r.choice(["gb", "emb", "ref", "sp", "lcl", "gi", "gnl", "pdb", "tpg", "dbj"])) + "|" + main
            else:
                ids = "gi|%d|" % num(r) + main
            return ids + title(r)
        if k < 0.55:
            ids = main
        elif k < 0.8:
            ids = main + "|" + make_one(r, r.choice(["gb", "emb", "ref", "sp", "lcl", "gi", "gnl", "pdb", "tpg", "dbj"]))
        else:
            ids = make_one(r, r.choice(["gb", "emb", "ref", "sp", "lcl", "gi", "gnl", "tr", "pir", "dbj"])) + "|" + main
        return ids + title(r)
    if group == "identifier_classic":
        tag = r.choice(["lcl", "gnl", "gi", "gb", "emb", "dbj", "ref", "sp", "tr", "pir", "prf", "gpp", "pdb"])
        w = make_one(r, tag)
        if r.random() < 0.15:
            w = w.upper() if r.random() < 0.5 else w.lower()
        if r.random() < 0.1:
            w = w + "|" + make_one(r, r.choice(CLASSIC_TAGS))
        return w + title(r)
    if group == "identifier_chains":
        k = r.randint(2, 4)
        tags = [r.choice(CLASSIC_TAGS) for _ in range(k)]
        w = "|".join(make_one(r, t) for t in tags)
        if is_bad():
            w += "|" + r.choice(["junk", "xx", "a|b", "zz|"])
        return w + title(r)
    if group == "identifier_titles":
        return title_defline(r, i)
    if group == "identifier_ranges":
        return range_defline(r, i)
    if group.startswith("identifier_acc"):
        return acc_defline(r, group, i)
    if group == "identifier_refusals":
        return refusal_defline(r, i)
    raise ValueError(group)


def title_defline(r, i):
    idpart = r.choice(["lcl|t%d" % i, "t%d" % i, "gb|AB%06d.1|" % r.randint(1, 999999), "ref|NP_%06d.1|" % r.randint(1, 999999), "tpg|BK%06d.1|" % r.randint(1, 999999), "sp|P%05d|N%d_X" % (r.randint(1, 99999), i),
                       "ref|NM_%06d.1|" % r.randint(1, 999999), "pdb|1AB%d|A" % (i % 10), "gi|%d" % r.randint(1, 99999), "emb|CAA%05d.1|" % r.randint(1, 99999)])
    parts = [
        lambda: "", lambda: "", lambda: " " + " ".join(r.sample(WORDS, 2)),
        lambda: " TPA: " + " ".join(r.sample(WORDS, 2)), lambda: " tpa_exp: " + r.choice(WORDS), lambda: " MAG: " + r.choice(WORDS), lambda: " MAG " + r.choice(WORDS), lambda: " TSA:" + r.choice(WORDS),
        lambda: " UNVERIFIED: " + r.choice(WORDS), lambda: " UNVERIFIED_ORG:  " + r.choice(WORDS), lambda: " TPA: TPA: " + r.choice(WORDS), lambda: " TPA:", lambda: " TPA_inf: TSA: " + r.choice(WORDS),
        lambda: " " + r.choice(WORDS) + ", " + r.choice(WORDS) + " ;", lambda: " " + r.choice(WORDS) + " ,, " + r.choice(WORDS), lambda: " " + r.choice(WORDS) + "  " + r.choice(WORDS) + "   ",
        lambda: " " + r.choice(WORDS) + " ( " + r.choice(WORDS) + " ) x", lambda: " " + r.choice(WORDS) + ";" + r.choice(WORDS) + ",x", lambda: " " + r.choice(WORDS) + " ; ; " + r.choice(WORDS),
        lambda: " " + r.choice(WORDS) + ", [org] x", lambda: " " + r.choice(WORDS) + ". [org=x] y", lambda: " " + r.choice(WORDS) + " ~ ", lambda: " " + r.choice(WORDS) + ";;;~~,, ", lambda: " " + r.choice(WORDS) + "...",
        lambda: " a &amp; b", lambda: " a &lt;b&gt; &quot;c&quot;", lambda: " x &apos;y&apos; z", lambda: " &#65;&#x42;&#99;", lambda: " caf&eacute; &copy; &frac12; &nbsp; q", lambda: " &amp;amp; &amp;lt;",
        lambda: " x &#1; y", lambda: " x &#0; y", lambda: " x &#9; y", lambda: " ent &Xi; &xi; &AMP; &Amp;", lambda: " ends &amp;", lambda: " ends &lt; ,", lambda: " ends &#65;", lambda: " a & b &c d;",
        lambda: " a&;b &# &#x; &#xZZ; &#65 b", lambda: " y &lt;", lambda: " y &#38; y", lambda: " y &sup2;", lambda: " &#x41;&#X42;", lambda: " &nbsp;&nbsp;", lambda: " semi&#59; x&#44;",
        lambda: " tab\there", lambda: "\ttab first", lambda: " ctrl\x01x", lambda: " nl\x0bx", lambda: " [organism=Homo sapiens] x", lambda: " x [gene=abc] [protein=y]", lambda: " [a=b]", lambda: "  leading   spaces",
        lambda: " " + "x" * r.randint(30, 400), lambda: " long, " + ("word, " * r.randint(20, 80)), lambda: " " + r.choice(WORDS) + "\t" + r.choice(WORDS), lambda: " p53 (TP53) ; gene",
        lambda: " ,leading comma", lambda: " ;semi", lambda: " ( x )", lambda: " x (", lambda: " ) x", lambda: " ) ( x", lambda: " 1,2,3 , 4 ;5 ; 6",
    ]
    if is_bad():
        return idpart + r.choice([" y &alpha; z", " y &#256; z", " y &euro; z", " &#99999999999; q", " &Alpha;", " &#x20ac;", " &hellip; x", " x&mdash;y"])
    return idpart + r.choice(parts)()


def range_defline(r, i):
    base = r.choice(["rng%d" % i, "lcl|rng%d" % i, "gb|AB%06d.1|" % r.randint(1, 999999), "gi|%d" % r.randint(1, 99999), "sp|P%05d|N" % r.randint(1, 99999)])
    k = r.random()
    if k < 0.28:
        base += ":%d-%d" % (r.randint(1, 50), r.randint(51, 400))
    elif k < 0.36:
        base += ":c%d-%d" % (r.randint(51, 400), r.randint(1, 50))
    elif k < 0.40:
        base += ":%d-%d" % (r.randint(51, 400), r.randint(1, 50))  # start > end: no range
    elif k < 0.44:
        base += ":c%d-%d" % (r.randint(1, 50), r.randint(51, 400))
    elif k < 0.5:
        base += r.choice([":1-", ":-5", ":1-5-7", ":C5-1", ":+1-5", ":1-5c", ":0-5", ":1-1", ":c5-5", ":01-05", ":1-4294967295", ":4294967295-4294967296", ":1-99999999999", ":5-4:1-3", ":1-3:5-4", ":c-5-1"])
    elif k < 0.58:
        base += r.choice(["a,b", ",", "x,y,z"]) if "|" not in base else ""
        base = base if "|" in base else base
    elif k < 0.66:
        base = r.choice(["a", "b%d" % i]) + r.choice(["[x=y]", "[a b", "[ab=", "[a-b_c=d]", "[1234567890123456789012345678901234567890]", "[x y=z]", "[x"]) + r.choice(["", "t", " t"])
    elif k < 0.76:
        n = r.choice([30, 40, 44, 46, 47, 48, 49, 50, 50, 51, 52])
        base = r.choice(["lcl|", ""]) + "1" + alnum(r, n - 1, string.digits + "-_.")
    elif k < 0.86:
        n = r.choice([20, 30, 40, 48, 49, 50, 50, 51, 52])
        base = r.choice(["lcl|", "", "gnl|db|", "gb|AB1.1|", "x"]) + "".join(r.choice(string.ascii_letters) for _ in range(n))
    elif k < 0.92:
        base = "gnl|db|" + "".join(r.choice(string.digits) for _ in range(r.choice([20, 40, 48, 49, 50, 50, 51])))
    else:
        base = "gb|AA" + "1" * r.choice([10, 20, 26, 27, 27, 28, 29, 30, 31]) + r.choice(["|", ".1|n", ""])
    return base + title(r)


def pick_special(r):
    prefix, digits, nums = r.choice(SPECIALS if r.random() < 0.5 or not SPECIALS_TABLE else SPECIALS_TABLE)
    n = r.choice(nums) if r.random() < 0.85 else r.randint(0, 10 ** digits - 1)
    return prefix, digits, n


def acc_defline(r, group, i):
    kind = group.split("_", 2)[2]
    if kind == "protein":
        letters, digits = r.choice(FORMATS_PROT)
        prefix = alnum(r, letters, A) if r.random() < 0.9 else alnum(r, 2, A) + "_"
        word = prefix + "%0*d" % (digits, r.randint(0, 10 ** digits - 1)) + ver(r)
    elif kind == "nucleotide":
        letters, digits = r.choice(FORMATS_NUC)
        word = alnum(r, letters, A) + "%0*d" % (digits, r.randint(0, 10 ** digits - 1)) + ver(r)
    elif kind == "refseq":
        word = r.choice(REFSEQ_PREFIXES) + "_" + ("" if r.random() < 0.7 else alnum(r, r.randint(1, 5), A)) + "%0*d" % (r.choice([5, 6, 7, 8, 9, 10, 11]), r.randint(0, 99999999)) + ver(r)
        if r.random() < 0.1:
            word = word.lower()
    elif kind == "special":
        prefix, digits, n = pick_special(r)
        word = prefix + "%0*d" % (digits, n) + ver(r)
    else:  # forms
        word = r.choice([
            lambda: "%d%s" % (r.randint(1, 9), alnum(r, 3, A + string.digits)), lambda: "%d%s_%s" % (r.randint(1, 9), alnum(r, 3, A), r.choice("ABCDab12")),
            lambda: "%d%s|%s" % (r.randint(1, 9), alnum(r, 3, A), r.choice("ABCD")), lambda: "%d%s-%s" % (r.randint(1, 9), alnum(r, 3, A), alnum(r, 2, A)),
            lambda: "%d%s%s" % (r.randint(1, 9), alnum(r, 3, A), r.choice("ABC")), lambda: "%s%d%s%s%s%d" % (r.choice("OPQ"), r.randint(0, 9), alnum(r, 3, A + string.digits), "", "", r.randint(0, 9)),
            lambda: "%s%d%s%s%d" % (r.choice("ABCDEFGHIJKLMNRSTUVWXYZ"), r.randint(0, 9), alnum(r, 1, A), alnum(r, 2, A + string.digits), r.randint(0, 9)) + alnum(r, 0),
            lambda: "%s%d%s%d%s%s%d" % (r.choice("ABCDEFGHIJKLMNRSTUVWXYZ"), r.randint(0, 9), alnum(r, 1, A), r.randint(0, 9), alnum(r, 1, A), alnum(r, 2, A + string.digits), r.randint(0, 9)),
            lambda: "%d%s" % (r.randint(100000, 9999999), r.choice(["A", "AB", "A:", "AB:", ""])) , lambda: "%s:%s" % (r.choice(["SRA", "sra", "SGD", "TIGR", "LRG", "MIPS", "HOOD", "WUGSC", "TI", "dbx", "NCBI_GENOMES", "ATGC"]), alnum(r, 5, string.ascii_lowercase + string.digits)),
            lambda: alnum(r, r.randint(1, 8), A + string.digits), lambda: "%d" % r.randint(1, 99999999), lambda: "%d.%d" % (r.randint(1, 999), r.randint(1, 3)), lambda: "x%d,y" % r.randint(1, 99),
        ])()
        if r.random() < 0.25:
            word = word.lower()
    return word + title(r)


def refusal_defline(r, i):
    if not is_bad():
        return make_one(r, r.choice(["gb", "lcl", "ref", "sp", "pdb", "gi", "emb"])) + title(r)
    cases = ["|", "||", "|x", "x|", "lcl|", "lcl||", "gb|", "gb||", "gb||x", "gnl|db", "gnl||x", "gnl|db|", "gi|", "gi|x", "gi|-1", "bbs|", "bbs|x", "gim|5", "gim|x", "pat|US", "pat|US|1", "pdb|", "pdb|1A", "pdb|123456|A",
             "gb|AB123456.0|", "gb|AB123456.|", "gb|AB123456.x|", "ab|c", "abc|d|e", "abc|d|e|f", "xyz|1", "gb|A|gb|A|", "[a=b] t", "a[b=c] t", ">x", "a b", "tpg|", "nat|", "sp|", "pir||", "prf||", "emb|CAA1|n|extra", "gb|A|zz|B",
             "ref|NP_000001.1|gb", "gb|AB1.1|gi|5", "gi|5|gi|6", "lcl|a|lcl|b", "gnl|db|x|gnl|db|y", "dbSNP|rs123|x", "gnl|dbSNP|a|b|c", "pdb|1ABC|A|pdb|2ABC|B", "gb|AB1.1|junk|x", "AB123456.0", "NP_000001.0", "NP_000001.", "P12345.2",
             "P12345.0", "1ABC.1", "SRA:", ":x", "SRA:a:b", "gpp|", "pgp|us|1|x", "pat|us|1|-1"]
    k = i % (len(cases) + 20)
    w = cases[k] if k < len(cases) else r.choice(cases)
    if r.random() < 0.08:
        w = w.upper()
    return w + title(r)


# ---------------------------------------------------------------------------------------------------------
def make_identifier_run(r, group, i):
    kind, o, queries, subjects, mode = more.make_run(r, "multi_query" if r.random() < 0.8 else "parse_deflines", i)
    o["comp_based_stats"] = r.choice([0, 2, 0])
    o["parse_deflines"] = True
    if o.get("subject_besthit") and o.get("qcov_hsp_perc"):
        o["subject_besthit"] = None  # -qcov_hsp_perc with -subject_besthit reads freed memory in the program (F501): not a property of the identifiers
    if group == "identifier_titles" and r.random() < 0.3:
        o["parse_deflines"] = None  # the title clean-up applies without -parse_deflines too
    if r.random() < 0.25:
        mode = "db"
    else:
        mode = "subject"
    queries = queries[:r.choice([1, 2, 2, 3, 4])]
    subjects = subjects[:max(1, min(len(subjects), r.choice([2, 3, 4, 5])))]
    ST["n"] = 0
    ST["bad_at"] = r.randint(1, len(queries) + len(subjects)) if (group == "identifier_refusals" or r.random() < 0.14) else -1
    if group == "identifier_refusals":
        queries, subjects = queries[:1], subjects[:1]
        ST["bad_at"] = r.randint(1, 2)
    used = set()
    qd = deflines_for(r, group, len(queries), used)
    sd = deflines_for(r, group, len(subjects), used)
    if mode == "db":
        # a database made without -parse_seqids keeps the defline as the title: the subjects of a database are plain titles
        sd = [d.split("|")[-1] if r.random() < 0.3 else d for d in sd]
    if o.get("parse_deflines") is None:
        # without -parse_deflines the identifier of a query is Query_N: the deflines may not contain a control character in the middle of the query word
        pass
    return kind, o, [(d, s) for d, (_, s) in zip(qd, queries)], [(d, s) for d, (_, s) in zip(sd, subjects)], mode


class _Out:
    def __init__(self, cp):
        self.returncode = cp.returncode
        self.stdout = cp.stdout.decode("latin-1")
        self.stderr = cp.stderr.decode("latin-1")


def run_blastp(d, queries, subjects, o, mode):
    """more.run_blastp that keeps the bytes of the report (an entity of the title can print a Latin-1 character)"""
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


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    more.GROUPS = GROUPS
    original = more.make_run
    more.make_run = lambda r, group, piece: make_identifier_run(r, group, piece) if group in GROUPS else original(r, group, piece)
    more.run_blastp = run_blastp
    plain_parse = more.parse

    def escape(x):
        return x.replace("\\", "\\\\").replace("\t", "\\t").replace("\n", "\\n").replace("\r", "\\r")

    def parse(out, d):
        # the XML writer fails at a title with a character above 255 (an entity such as &hellip; or &#300;): message on stderr, exit code 0, a report that ends before the iteration = a refusal
        if "Failed s_BlastXMLAddIteration" in out.stderr and "CUtf8" in out.stderr:
            return "refused", "XML writer: Failed to convert symbol to requested encoding", [], [], {}
        try:
            if "\r" in out.stdout:
                out.stdout = out.stdout.replace("\r", "&#13;")  # an XML parser turns a literal CR into LF; the title holds a CR (entity &#13;)
            status, msg, rows, iters, st = plain_parse(out, d)
            # a TAB or line break inside an identifier, definition or accession would break the TSV rows: written with backslash escapes (the reader of the corpus undoes them)
            for r in rows:
                for k in (1, 2, 3):
                    r[k] = escape(r[k])
            return status, msg, rows, iters, st
        except more.ET.ParseError as e:
            # the XML writer of the program fails at a title with a character above 255 (an entity such as &hellip; or &#300;): message on stderr, exit code 0, truncated report = a refusal
            if "Failed s_BlastXMLAddIteration" in out.stderr and "CUtf8" in out.stderr:
                return "refused", "XML writer: Failed to convert symbol to requested encoding", [], [], {}
            raise

    more.parse = parse
    # a defline can hold control characters: the JSON of the cases keeps them, the TSV must not (they are escaped by json.dumps)
    more.main()


if __name__ == "__main__":
    main()
