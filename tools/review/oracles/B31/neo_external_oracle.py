"""NEO-EXTERNAL-001 oracle: published vendor output of NetMHCpan-4.1 / NetMHCIIpan-4.0, parsed by an independent reference.

What it computes
    1. parse rows   - the data rows of vendor-published example outputs (DTU Health Tech NetMHCpan-4.1b `test.tar.gz`,
       the two service pages' example outputs) read by (a) an independent header-driven reference reader written here
       from the documented column list and (b) the original openvax `mhctools` 4.38.1 parsers
       (`parse_netmhcpan_to_preds`, `parse_netmhciipan4_stdout`); both must agree on every row, otherwise the script aborts.
    2. file facts   - machine-checked facts about the full vendor files (946 FASTA rows = sum(N-L+1); Pos is 1-based;
       BindLevel == rank thresholds; footer counts == data rows; allele input/print-name rule over the vendor `allelenames`).
    3. writer       - the expected text of the input files / command lines, transcribed from the vendor's published examples
       (`peptide.example.php`, the vendor `comm` command lines, the option table printed in every 4.1b output header).
    4. funnel       - hand-computed worked examples of the calibration rule (order statistic of the vendor positives) and of the
       pre-filter / union, evaluated by a plain-Python reference of the rule written in the TestSpec; every case is also
       asserted against the closed-form value written in Evidence section "Funnel hand computations".

Sources (opened 2026-12-23, client name Seqeron-review/1.0)
    https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/test.tar.gz   sha256 33f802f328f751d0b6e6bc6b7328049be8ce4f1bb8927aa2bea0953cbda6cfb7
    https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/data.tar.gz   (members data/allelenames, data/version only)
    https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.0/data.tar.gz (member data/allele.list only)
    https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/  and  .../NetMHCIIpan-4.0/   (example outputs on the pages)
    PyPI mhctools 4.38.1 (Apache-2.0)  -> reference parsers, pip install mhctools==4.38.1
Redistribution: the vendor publishes no licence for these example files. Only short transcribed fragments (<= 12 data rows,
the vendor's own demonstration data: 10 test peptides, 1 FASTA of a public bovine protein) are committed, with citation.
No vendor binary, model, threshold table or training data is read or stored. No patient data.

Independent of the C# code. Nothing from src/ is read.

usage
    python3 neo_external_oracle.py OUT_DIR      # writes OUT_DIR/neo_external_parse_oracle.jsonl and
                                                #        OUT_DIR/neo_external_funnel_oracle.jsonl ; then gzip -n -9 both, keep only the .gz
Reference run: python 3.13, mhctools 4.38.1 (venv), network: services.healthtech.dtu.dk only.
"""
import hashlib
import html
import io
import json
import math
import os
import re
import sys
import tarfile
import urllib.request

UA = {"User-Agent": "Seqeron-review/1.0"}
BASE = "https://services.healthtech.dtu.dk/services/"
TEST_SHA256 = "33f802f328f751d0b6e6bc6b7328049be8ce4f1bb8927aa2bea0953cbda6cfb7"


def fetch(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=300) as r:
        return r.read()


def stream_members(url, wanted):
    """Stream a .tar.gz and return {member: bytes} for the wanted members only."""
    req = urllib.request.Request(url, headers=UA)
    out = {}
    with urllib.request.urlopen(req, timeout=600) as r, tarfile.open(fileobj=r, mode="r|gz") as tf:
        for m in tf:
            if m.name in wanted:
                out[m.name] = tf.extractfile(m).read()
                if len(out) == len(wanted):
                    break
    return out


# ------------------------------------------------------------------ reference reader (independent of C# and of mhctools)
SEP = re.compile(r"^\s*-{20,}\s*$")


def ref_parse(text):
    """Header-driven reference reader. Returns (version, rows, footers).

    A table starts after a dashed line followed by a header line that contains `Pos` and (`HLA` or `MHC`).
    A data row is the whitespace tokens of a line whose first token is an integer. The header names give the
    names of the first len(header)-1 tokens (the last header, BindLevel, is optional and takes 0, 1 or 2 tokens: '<= SB', '<=SB', '').
    """
    version = None
    m = re.search(r"^\s*#\s*(NetMHC(?:II)?pan)\s+version\s+(\S+)", text, re.M | re.I)
    if m:
        version = (m.group(1), m.group(2))
    rows, footers = [], []
    header = None
    for line in text.split("\n"):
        s = line.strip()
        if SEP.match(line):
            continue
        toks = s.split()
        if toks and toks[0] in ("Pos", "pos") and ("HLA" in toks or "MHC" in toks):
            header = toks
            continue
        if header and toks and re.fullmatch(r"\d+", toks[0]):
            names = [h for h in header if h != "BindLevel"]
            vals = toks[: len(names)]
            rest = toks[len(names):]
            if len(vals) != len(names):
                raise ValueError("short row: " + line)
            row = dict(zip(names, vals))
            level = "".join(rest).replace("<=", "")
            row["BindLevel"] = level if level in ("SB", "WB") else ("" if not rest else "?" + level)
            rows.append(row)
        elif s.startswith("Protein "):
            mm = re.match(r"Protein (\S+)\. Allele (\S+)\. Number of high binders (\d+)\. Number of weak binders (\d+)\. Number of peptides (\d+)", s)
            footers.append({"protein": mm.group(1), "allele": mm.group(2), "sb": int(mm.group(3)), "wb": int(mm.group(4)), "n": int(mm.group(5))})
    return version, rows, footers


def num(x):
    return float(x)


def allele_key(a):
    """Matching key of the TestSpec (ASSUMPTION F5): upper-case, drop a leading HLA-, drop the characters * : _ -"""
    a = a.upper()
    if a.startswith("HLA-"):
        a = a[4:]
    return re.sub(r"[*:_\-]", "", a)


# ------------------------------------------------------------------ fixtures
def data_rows(text, n=None, pick=None):
    lines = text.split("\n")
    out = []
    for i, l in enumerate(lines):
        if re.match(r"^\s+\d+\s+(HLA-|USER_DEF|DRB|H-2)", l):
            out.append(i)
    return lines, out


def cut(text, first_rows, keep_footer):
    """Keep preamble (everything up to and including the header + dashed line) and the first `first_rows` data rows."""
    lines = text.split("\n")
    idx = [i for i, l in enumerate(lines) if re.match(r"^\s+\d+\s+\S+\s+\S+", l) and "Pos" not in l and not l.strip().startswith("#")]
    head_end = idx[0]
    keep = lines[:head_end] + [lines[i] for i in idx[:first_rows]]
    if keep_footer:
        keep += lines[idx[-1] + 1:]
    return "\n".join(keep) + "\n"


def web_fragment(page_html, start_marker, end_marker):
    t = html.unescape(page_html)
    i = t.index(start_marker, t.index("Output format") if start_marker.startswith("# NetMHCIIpan") else 0)
    j = t.index(end_marker, i)
    return t[i:j]


def main(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    tgz = fetch(BASE + "NetMHCpan-4.1/test.tar.gz")
    sha = hashlib.sha256(tgz).hexdigest()
    assert sha == TEST_SHA256, sha
    files = {}
    with tarfile.open(fileobj=io.BytesIO(tgz), mode="r:gz") as tf:
        for m in tf:
            if m.isfile():
                files[os.path.basename(m.name)] = tf.extractfile(m).read().decode("ascii")

    # --- the full-file facts -------------------------------------------------------------------------------------
    fasta_seq = "".join(l.strip() for l in files["test.fsa"].split("\n") if l and not l.startswith(">"))
    v, rows, foot = ref_parse(files["test.fsa.out"])
    n_expected = sum(len(fasta_seq) - L + 1 for L in (8, 9, 10, 11))
    pos_ok = sum(fasta_seq[int(r["Pos"]) - 1: int(r["Pos"]) - 1 + len(r["Peptide"])] == r["Peptide"] for r in rows)
    lvl_bad = 0
    for r in rows:
        x = num(r["%Rank_EL"])
        exp = "SB" if x < 0.5 else "WB" if x < 2.0 else ""
        lvl_bad += (exp != r["BindLevel"])
    facts = {
        "kind": "file_facts", "file": "test.fsa.out", "sequence_length": len(fasta_seq), "rows": len(rows),
        "rows_expected_sum_N_minus_L_plus_1": n_expected, "pos_one_based_matches": pos_ok, "bindlevel_mismatch_vs_thresholds": lvl_bad,
        "footer": foot, "sb_rows": sum(r["BindLevel"] == "SB" for r in rows), "wb_rows": sum(r["BindLevel"] == "WB" for r in rows),
        "lengths": {str(L): sum(len(r["Peptide"]) == L for r in rows) for L in (8, 9, 10, 11)},
        "version": v, "test_tar_sha256": sha,
    }
    assert facts["rows"] == n_expected == foot[0]["n"] == pos_ok and lvl_bad == 0
    assert (facts["sb_rows"], facts["wb_rows"]) == (foot[0]["sb"], foot[0]["wb"])
    for name in ("test.pep.out", "test.pep_wBA.out", "test.pep_userMHC.out"):
        _, r2, f2 = ref_parse(files[name])
        assert len(r2) == f2[0]["n"] == 10, name
        facts.setdefault("pep_files_rows", {})[name] = len(r2)

    fixtures = []

    def add(fid, source, cls, text, note=""):
        fixtures.append({"kind": "fixture", "id": fid, "source": source, "mhc_class": cls, "text": text, "note": note})

    add("I-pep-EL", "vendor test.tar.gz test/test.pep.out (netMHCpan 4.1b, `-p test.pep`)", "I", "# NetMHCpan version" + files["test.pep.out"].split("# NetMHCpan version", 1)[1])
    add("I-pep-ELBA", "vendor test.tar.gz test/test.pep_wBA.out (`-p test.pep -BA`)", "I", "# NetMHCpan version" + files["test.pep_wBA.out"].split("# NetMHCpan version", 1)[1])
    add("I-pep-userMHC", "vendor test.tar.gz test/test.pep_userMHC.out (`-hlaseq B0702.fsa -p test.pep`)", "I", "# NetMHCpan version" + files["test.pep_userMHC.out"].split("# NetMHCpan version", 1)[1],
        "rank not available -> printed -99.900")
    fsa = "# NetMHCpan version" + files["test.fsa.out"].split("# NetMHCpan version", 1)[1]
    add("I-fsa-EL-12rows", "vendor test.tar.gz test/test.fsa.out (`netMHCpan test.fsa`), first 12 data rows, footer omitted", "I", cut(fsa, 12, False))
    sb_lines = [l for l in fsa.split("\n") if l.rstrip().endswith("<= SB")]
    wb_lines = [l for l in fsa.split("\n") if l.rstrip().endswith("<= WB")][:2]
    head = cut(fsa, 0, False).rstrip("\n").split("\n")
    add("I-fsa-EL-bindlevels", "vendor test.fsa.out, the one SB row and the first two WB rows (rows kept verbatim, others omitted)", "I",
        "\n".join(head + wb_lines + sb_lines) + "\n")

    p1 = fetch(BASE + "NetMHCpan-4.1/").decode("utf-8", "replace")
    f1 = web_fragment(p1, "# NetMHCpan version 4.1", "</pre>")
    add("I-web-example", "NetMHCpan-4.1 service page, EXAMPLE (Gag_180_209, HLA-A*0301, lengths 8-12); header spells %Rank column `Rnk_EL`", "I", f1.rstrip() + "\n")
    p2 = fetch(BASE + "NetMHCIIpan-4.0/").decode("utf-8", "replace")
    f2 = web_fragment(p2, "# NetMHCIIpan version 4.0", "</pre>")
    add("II-web-example", "NetMHCIIpan-4.0 service page, EXAMPLE OUTPUT (P9WNK5, DRB1_0101, length 15)", "II", f2.rstrip() + "\n")

    # mhctools test fixtures (Apache-2.0): layouts not published by the vendor as standalone text
    add("I-multi-allele", "mhctools 4.38.1 tests/test_mhc_formats.py test_multi_allele_netmhcpan41_skips_interblock_headers (Apache-2.0); layout not verified against a vendor file", "I",
        "# NetMHCpan version 4.1b\n\n# Input is in PEPTIDE format\n\n# Make both EL and BA predictions\n\n"
        "HLA-A02:01 : Distance to training data  0.000 (using nearest neighbor HLA-A02:01)\n\n"
        "# Rank Threshold for Strong binding peptides   0.500\n# Rank Threshold for Weak binding peptides   2.000\n"
        + "-" * 123 + "\n Pos         MHC        Peptide      Core Of Gp Gl Ip Il        Icore        Identity  Score_EL %Rank_EL Score_BA %Rank_BA  Aff(nM) BindLevel\n" + "-" * 123 + "\n"
        "   1 HLA-A*02:01       SIINFEKL SII-NFEKL  0  0  0  3  1     SIINFEKL         PEPLIST 0.0100620    6.723 0.110414   20.171 15140.42\n" + "-" * 123 + "\n\n"
        "Protein PEPLIST. Allele HLA-A*02:01. Number of high binders 0. Number of weak binders 0. Number of peptides 1\n\n" + "-" * 83 + "\n"
        "HLA-A24:02 : Distance to training data  0.000 (using nearest neighbor HLA-A24:02)\n" + "-" * 123 + "\n Pos         MHC        Peptide      Core Of Gp Gl Ip Il        Icore        Identity  Score_EL %Rank_EL Score_BA %Rank_BA  Aff(nM) BindLevel\n" + "-" * 123 + "\n"
        "   1 HLA-A*24:02       SIINFEKL SII-NFEKL  0  0  0  3  1     SIINFEKL         PEPLIST 0.0200000    4.000 0.200000   10.000  5000.00\n" + "-" * 123 + "\n\n"
        "Protein PEPLIST. Allele HLA-A*24:02. Number of high binders 0. Number of weak binders 0. Number of peptides 1\n",
        "synthetic second block: values chosen by this oracle script to exercise the multi-block layout, NOT vendor numbers")
    add("II-v40-BA-layout", "mhctools 4.38.1 tests/test_mhc_formats.py test_netmhciipan4_with_bind_level (Apache-2.0); layout not verified against a vendor file", "II",
        "# NetMHCIIpan version 4.0\n\n# Allele: DRB1_0101\n" + "-" * 140 + "\n"
        " Pos           MHC              Peptide   Of        Core  Core_Rel        Identity      Score_EL %Rank_EL Exp_Bind      Score_BA  Affinity(nM) %Rank_BA  BindLevel\n" + "-" * 140 + "\n"
        "   1     DRB1_0101      PAPAPSWPLSSSVPS    4   PSWPLSSSV     0.327            test      0.000857    79.79       NA      0.327674       1442.91    54.35\n"
        "   2     DRB1_0101      GAATVAAGAATTAAG    4   VAAGAATTA     0.920            test      0.800000     0.50     0.000      0.514261        191.63    17.98 <=SB\n",
        "values are the mhctools authors'; Pos=1 first row")

    expected = []
    mh_ok = True
    try:
        from mhctools.parsing import parse_netmhcpan_to_preds, parse_netmhciipan4_stdout
        import mhctools
        mh_version = mhctools.__version__
    except Exception as e:  # pragma: no cover
        parse_netmhcpan_to_preds = parse_netmhciipan4_stdout = None
        mh_version = None
        mh_ok = False
        print("WARNING: mhctools not importable, cross-check skipped:", e, file=sys.stderr)

    for fx in fixtures:
        v, rows, foot = ref_parse(fx["text"])
        fx["version"] = None if v is None else list(v)
        fx["rows"] = rows
        fx["footers"] = foot
        if foot and fx["id"] in ("I-pep-EL", "I-pep-ELBA", "I-pep-userMHC", "I-multi-allele"):
            for f in foot:
                assert f["n"] >= 1
        if mh_ok:
            if fx["mhc_class"] == "I":
                preds = parse_netmhcpan_to_preds(fx["text"])
                el = [p for p in preds if "presentation" in str(p.kind).lower()]
                ba = [p for p in preds if "affinity" in str(p.kind).lower()]
                assert len(el) == len(rows), (fx["id"], len(el), len(rows))
                rank_key = "%Rank_EL" if "%Rank_EL" in rows[0] else None
                for r, p in zip(rows, el):
                    assert p.peptide == r["Peptide"] and p.allele == r["HLA" if "HLA" in r else "MHC"].replace("*", "*"), (fx["id"], r["Peptide"], p.allele)
                    assert p.offset == int(r["Pos"]) - 1
                    assert abs(p.score - float(r["Score_EL"])) < 1e-9
                    if rank_key:
                        assert abs(p.percentile_rank - float(r[rank_key])) < 1e-9
                for r, p in zip(rows, ba):
                    assert abs(p.value - float(r["Aff(nM)"])) < 1e-6 and abs(p.percentile_rank - float(r["%Rank_BA"])) < 1e-9
            else:
                preds = parse_netmhciipan4_stdout(fx["text"], mode="elution_score")
                assert len(preds) == len(rows), fx["id"]
                for r, p in zip(rows, preds):
                    assert p.peptide == r["Peptide"] and abs(p.score - float(r["Score_EL"])) < 1e-9 and abs(p.percentile_rank - float(r["%Rank_EL"])) < 1e-9
                    assert p.offset == int(r["Pos"]) - 1
        fx["cross_checked_with"] = (f"mhctools {mh_version}: peptide, allele, 0-based offset (= Pos-1), score; rank compared only when the header spells %Rank_EL"
                                    if mh_ok else "none")

    seqs = {"Gag_180_209": "TPQDLNTMLNTVGGHQAAMQMLKETINEEA",
            "P9WNK5": "MAEMKTDAATLAQEAGNFERISGDLKTQIDQVESTAGSLQGQWRGAAGTAAQAAVVRFQEAANKQKQELDEISTNIRQAGVQYSRADEEQQQALSSQMGF"}
    assert seqs["Gag_180_209"] in html.unescape(p1) and seqs["P9WNK5"] in html.unescape(p2)
    for fx in fixtures:
        if fx["id"] in ("I-web-example", "II-web-example"):
            sq = seqs["Gag_180_209" if fx["id"] == "I-web-example" else "P9WNK5"]
            assert all(sq[int(r["Pos"]) - 1: int(r["Pos"]) - 1 + len(r["Peptide"])] == r["Peptide"] for r in fx["rows"])
    source_seqs = {"kind": "source_sequences", "sequences": seqs, "note": "published verbatim in the example blocks of the two service pages; Pos-1 indexing verified for every committed web-example row"}

    # --- allele-name rule over the vendor tables --------------------------------------------------------------
    nm = stream_members(BASE + "NetMHCpan-4.1/data.tar.gz", {"data/allelenames", "data/version"})
    allelenames = nm["data/allelenames"].decode().split("\n")
    pairs = [l.split() for l in allelenames if l.strip()]
    asterisk_in_input = sum("*" in a for a, _ in pairs)
    hla = [(a, b) for a, b in pairs if a.startswith("HLA-")]
    rule_ok = 0
    for a, b in hla:
        locus = re.match(r"HLA-([A-Z]+)", a).group(0)
        rule_ok += (b == locus + "*" + a[len(locus):])
    sample = sorted([(a, b) for a, b in hla if a in ("HLA-A02:01", "HLA-A0201", "HLA-A01:01", "HLA-A03:01", "HLA-A24:02", "HLA-B07:02", "HLA-B08:01", "HLA-B27:05",
                                                       "HLA-B15:01", "HLA-C07:02", "HLA-C0702", "HLA-E01:01", "HLA-G01:01")])
    version_file = nm["data/version"].decode().strip()
    canon = {}
    for a, b in pairs:
        canon.setdefault(allele_key(a), set()).add(b.replace(":", ""))
    key_collisions_I = sum(len(v) > 1 for v in canon.values())
    allele_facts = {"kind": "allele_names_I", "key_distinct": len(canon), "key_collisions": key_collisions_I, "entries": len(pairs), "hla_entries": len(hla), "input_names_with_asterisk": asterisk_in_input,
                    "print_name_equals_input_with_star_after_locus": rule_ok, "sample": sample, "version_file": version_file}
    assert asterisk_in_input == 0 and rule_ok == len(hla) and key_collisions_I == 0
    cl2 = stream_members(BASE + "NetMHCIIpan-4.0/data.tar.gz", {"data/allele.list"})["data/allele.list"].decode().split("\n")
    cl2 = [l.strip() for l in cl2 if l.strip()]
    pat_drb = re.compile(r"^(DRB[1345])_\d{4}$")
    pat_pair = re.compile(r"^HLA-(DPA1\d{4}-DPB1\d{4,5}|DQA1\d{4}-DQB1\d{4})$")
    keys2 = {}
    for x in cl2:
        keys2.setdefault(allele_key(x), []).append(x)
    class2_facts = {"kind": "allele_names_II", "key_distinct": len(keys2), "key_collisions": sum(len(v) > 1 for v in keys2.values()), "entries": len(cl2), "drb_underscore": sum(bool(pat_drb.match(x)) for x in cl2),
                    "dp_dq_pairs": sum(bool(pat_pair.match(x)) for x in cl2), "asterisk": sum("*" in x for x in cl2),
                    "other": [x for x in cl2 if not (pat_drb.match(x) or pat_pair.match(x))][:40],
                    "sample": [x for x in cl2 if x in ("DRB1_0101", "DRB1_0401", "DRB3_0101", "DRB5_0101", "HLA-DPA10103-DPB10201", "HLA-DQA10501-DQB10201", "HLA-DQA10501-DQB10301")]}

    # --- writer expectations (vendor published examples) --------------------------------------------------------
    pep_ex = fetch(BASE + "NetMHCpan-4.1/peptide.example.php").decode()
    pep_lines = [l.strip() for l in re.sub(r"<[^>]+>", "\n", pep_ex).split("\n")]
    pep9 = []
    for l in pep_lines:
        if re.fullmatch(r"[A-Z]{9}", l):
            pep9.append(l)
        elif pep9 and l == "":
            continue
        elif pep9 and l.startswith("or"):
            break
    writer = {"kind": "writer", "peptide_example_url": BASE + "NetMHCpan-4.1/peptide.example.php", "peptide_example": pep9,
              "peptide_file_text": "\n".join(pep9) + "\n",
              "vendor_test_pep": files["test.pep"], "vendor_comm": files["comm"], "vendor_test_fsa_first_line": files["test.fsa"].split("\n")[0],
              "fasta_example": {"ids": ["Gag_180_209"], "seqs": ["TPQDLNTMLNTVGGHQAAMQMLKETINEEA"],
                                "text": ">Gag_180_209\nTPQDLNTMLNTVGGHQAAMQMLKETINEEA\n"}}
    assert len(pep9) == 10
    # header option table of the 4.1b output (flags that the command builder may emit)
    opt_lines = [l for l in files["test.pep.out"].split("\n") if re.match(r"^#\t\[-", l)]
    writer["option_table_4_1b"] = [re.sub(r"\s+", " ", l[2:]).strip() for l in opt_lines if re.match(r"^#\t\[-(a|f|p|l|BA|rth|rlt|t|s|xls|xlsfile|inptype|hlaseq|listMHC|tdir|v)[\] ]", l)]

    # --- funnel hand computations -------------------------------------------------------------------------------
    funnel_rows = funnel_cases()

    with open(os.path.join(out_dir, "neo_external_parse_oracle.jsonl"), "w", encoding="utf-8", newline="\n") as f:
        for rec in [facts, allele_facts, class2_facts, writer, source_seqs] + fixtures:
            f.write(json.dumps(rec, ensure_ascii=False, sort_keys=True) + "\n")
    with open(os.path.join(out_dir, "neo_external_funnel_oracle.jsonl"), "w", encoding="utf-8", newline="\n") as f:
        for rec in funnel_rows:
            f.write(json.dumps(rec, sort_keys=True) + "\n")
    print("fixtures", len(fixtures), "funnel rows", len(funnel_rows), "mhctools", mh_version)


# ------------------------------------------------------------------ funnel reference (the rule of TestSpec section 2)
def calibrate(obs, vendor_cutoff, recall_target):
    """obs: list of (allele, [open ranks per model], vendor_rank). Returns per-model thresholds and recalls.

    Rule: positives P = {vendor_rank < vendor_cutoff} (strict, 'below the threshold' in the vendor documentation).
    k = ceil(recall_target * |P|) (computed with exact rational arithmetic on the decimal text of recall_target);
    t_m = k-th smallest open rank of model m among P; pass_m(x) = (x <= t_m) or x is NaN.
    """
    from fractions import Fraction
    P = [o for o in obs if o[2] < vendor_cutoff]
    if not P:
        raise ValueError("no positives")
    k = math.ceil(Fraction(str(recall_target)) * len(P))
    k = max(k, 1)
    nm = len(obs[0][1])
    th = []
    for m in range(nm):
        vals = sorted(o[1][m] for o in P)
        th.append(vals[k - 1])
    def passes(o):
        return any((math.isnan(o[1][m]) or o[1][m] <= th[m]) for m in range(nm))
    rec_m = [sum(o[1][m] <= th[m] for o in P) / len(P) for m in range(nm)]
    union_rec = sum(passes(o) for o in P) / len(P)
    forwarded = sum(passes(o) for o in obs)
    return {"positives": len(P), "k": k, "thresholds": th, "recall_per_model": rec_m, "recall_union": union_rec,
            "forwarded": forwarded, "n": len(obs), "forwarded_fraction": forwarded / len(obs)}


def funnel_cases():
    rows = []
    # Case A (Evidence 'Funnel hand computations' A): one model, 12 observations, cutoff 2.0 (class I weak-binder %Rank).
    # positives (vendor rank < 2): open ranks 0.1 0.4 0.8 1.5 6.0 ; negatives: 0.2 0.9 2.5 3.0 10 30 55
    posr = [0.1, 0.4, 0.8, 1.5, 6.0]
    negr = [0.2, 0.9, 2.5, 3.0, 10.0, 30.0, 55.0]
    obsA = [("HLA-A*02:01", [r], 0.3 + 0.2 * i) for i, r in enumerate(posr)] + [("HLA-A*02:01", [r], 3.0 + i) for i, r in enumerate(negr)]
    assert all(o[2] < 2.0 for o in obsA[:5]) and all(o[2] >= 2.0 for o in obsA[5:])
    for target, k_exp, t_exp, fwd_exp, rec_exp in [(0.5, 3, 0.8, 4, 0.6), (0.8, 4, 1.5, 6, 0.8), (0.9, 5, 6.0, 9, 1.0), (1.0, 5, 6.0, 9, 1.0), (0.2, 1, 0.1, 1, 0.2)]:
        r = calibrate(obsA, 2.0, target)
        assert r["k"] == k_exp and r["thresholds"] == [t_exp] and r["forwarded"] == fwd_exp and abs(r["recall_union"] - rec_exp) < 1e-12, (target, r)
        rows.append({"kind": "calibrate", "case": "A", "vendor_cutoff": 2.0, "recall_target": target, "observations": [[a, o, v] for a, o, v in obsA], **r})
    # Case B (two models; union): model 2 catches the positive that model 1 misses
    #   positives: m1 ranks [0.1,0.4,0.8,1.5,6.0], m2 ranks [5.0,0.5,0.9,2.0,0.7]; negatives m1 [0.2,0.9,2.5,3.0,10,30,55], m2 [20,25,0.3,40,50,60,70]
    m2p = [5.0, 0.5, 0.9, 2.0, 0.7]
    m2n = [20.0, 25.0, 0.3, 40.0, 50.0, 60.0, 70.0]
    obsB = [("HLA-A*02:01", [posr[i], m2p[i]], 0.3 + 0.2 * i) for i in range(5)] + [("HLA-A*02:01", [negr[i], m2n[i]], 3.0 + i) for i in range(7)]
    r = calibrate(obsB, 2.0, 0.8)
    # k=4: m1 thr = 4th smallest of [0.1,0.4,0.8,1.5,6.0] = 1.5 ; m2 thr = 4th smallest of [0.5,0.7,0.9,2.0,5.0] = 2.0
    assert r["thresholds"] == [1.5, 2.0]
    # per-model recall: m1 4/5 (misses 6.0 item), m2 4/5 (misses 5.0 item = first positive); union: item0 passes m1, item4 passes m2 => 5/5
    assert r["recall_per_model"] == [0.8, 0.8] and r["recall_union"] == 1.0
    # forwarded: positives 5 + negatives passing m1 (<=1.5: 0.2, 0.9) or m2 (<=2.0: 0.3) => negatives idx0 (m1 0.2), idx1 (m1 0.9), idx2 (m2 0.3) = 3 ; total 8
    assert r["forwarded"] == 8
    rows.append({"kind": "calibrate", "case": "B", "vendor_cutoff": 2.0, "recall_target": 0.8, "observations": [[a, o, v] for a, o, v in obsB], **r})
    # Case C: strictness of the positive definition (vendor rank == cutoff is NOT positive) and tie handling
    obsC = [("HLA-A*02:01", [1.0], 1.99), ("HLA-A*02:01", [2.0], 2.0), ("HLA-A*02:01", [1.0], 0.1), ("HLA-A*02:01", [3.0], 50.0)]
    r = calibrate(obsC, 2.0, 1.0)
    assert r["positives"] == 2 and r["thresholds"] == [1.0] and r["forwarded"] == 2  # open rank <= 1.0: the two positives only (vendor rank 2.0 is not below the cutoff; its open rank 2.0 > 1.0)
    rows.append({"kind": "calibrate", "case": "C", "vendor_cutoff": 2.0, "recall_target": 1.0, "observations": [[a, o, v] for a, o, v in obsC], **r})
    # Case D: NaN open rank is always forwarded (never dropped for lack of a score)
    obsD = [("HLA-A*02:01", [float("nan")], 5.0), ("HLA-A*02:01", [0.5], 0.5), ("HLA-A*02:01", [9.0], 9.0)]
    r = calibrate([(a, o, v) for a, o, v in obsD], 2.0, 1.0)
    assert r["thresholds"] == [0.5] and r["forwarded"] == 2
    rows.append({"kind": "calibrate", "case": "D", "vendor_cutoff": 2.0, "recall_target": 1.0,
                 "observations": [[a, [None if math.isnan(x) else x for x in o], v] for a, o, v in obsD], **{k: v for k, v in r.items()}})
    # Workload estimate of the roadmap: 300 missense mutations x 6 alleles, class I lengths 8..11, windows covering the mutated residue = L each
    windows = sum(range(8, 12))
    rows.append({"kind": "workload", "mutations": 300, "alleles": 6, "windows_per_mutation_per_allele": windows, "predictions": 300 * 6 * windows})
    assert windows == 38 and 300 * 6 * windows == 68400
    return rows


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    main(sys.argv[1])
