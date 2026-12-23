#!/usr/bin/env python3
"""NEO-PROCESS-001 oracle, part 1: TAP transport + proteasomal cleavage + combined score (independent of the C# code).

Research-grade, alpha, not for clinical or diagnostic use.

Reference tools and sources (all opened and RUN here; nothing below is a snapshot of the C# code):
  * NetCTL 1.1 / NetCTLpan 1.1 / NetChop 3.1 executables as distributed by the IEDB in IEDB_NetChop-3.0.tar.gz
    (https://downloads.iedb.org/tools/netchop/3.0/, md5 verified; CBS/DTU academic licence: the binaries and the network
    weights are used here ONLY to produce outputs and are NEVER committed).
      - tappred_mat + lib/data/tap.logodds.mat  : the NetCTL TAP matrix method (Peters et al. 2003 matrix; Larsen et al. 2005).
      - predict.py -m netctlpan -a HLA-A02:01 -l L : NetCTLpan 1.1 columns mhc / tap / cleavage / combined for 8..11-mers
        (cleavage = NetChop C-term 3.0 score at the C-terminal residue; combined = mhc + 0.225*cle + 0.025*tap).
      - predict.py -m netchop -p 0                : NetChop C-term 3.0 per-residue cleavage scores.
      - netctl_1_1_executable/test/test.out       : the example output SHIPPED with NetCTL 1.1 (supertype A1, 123-residue protein,
        columns aff, aff_rescale, cle, tap, COMB) transcribed as published worked example.
  * IEDB Analysis Resource MHC-I processing service (https://tools-cluster-interface.iedb.org/tools_api/processing/, method=recommended,
    proteasome=immuno|constitutive): columns proteasome_score, tap_score, processing_score (ProteaSMM, Tenzer 2005; TAP of Peters 2003).
  * epytope 4.0.1 sdist from PyPI (BSD-3-Clause, (c) 2020 Schubert, Walzer, Brachvogel, Szolek, Mohr, Kohlbacher): the matrices
    smmtap_9, proteasmm_i_10, proteasmm_c_10 (values only; they are redistributable under BSD-3). The script checks that smmtap_9 is
    identical to the NetCTL file tap.logodds.mat.
Row kinds written: meta, matrices, tap_matrix_identity, tappred (raw original binary), netctlpan (8..11-mers), netchop (per residue),
  netctl_test (shipped example), iedb (processing service), proteins.
Usage (needs: python3 >= 3.9, tcsh, gawk or mawk, network to downloads.iedb.org / pypi.org / files.pythonhosted.org /
  tools-cluster-interface.iedb.org; neutral client name Seqeron-review/1.0; about 3 minutes):
    python3 -I tools/review/oracles/B31/neo_process_oracle.py
Output: tests/Seqeron/Seqeron.Genomics.Tests/TestData/NetCtl/neo_process_oracle.jsonl.gz
"""
import ast, gzip, hashlib, io, json, math, os, random, re, shutil, subprocess, sys, tarfile, tempfile, urllib.parse, urllib.request
from pathlib import Path

UA = {"User-Agent": "Seqeron-review/1.0"}
TAR_URL = "https://downloads.iedb.org/tools/netchop/3.0/IEDB_NetChop-3.0.tar.gz"
TAR_MD5 = "85df80264927121e3a1ea8c3acbc6f15"
IEDB_API = "https://tools-cluster-interface.iedb.org/tools_api/processing/"
OUT = Path(__file__).resolve().parents[4] / "tests/Seqeron/Seqeron.Genomics.Tests/TestData/NetCtl/neo_process_oracle.jsonl.gz"

# Public viral protein (influenza A matrix protein 2, UniProt Q1WPY8, the IEDB tool's own example input).
M2 = "MSLLTEVETPIRNEWGCRCNDSSDPLVVAASIIGIVHLILWIIDRLFSKSIYRIFKHGLKRGPSTEGVPESMREEYREEQQNAVDADDGHFVSIELE"
AA = "ACDEFGHIKLMNPQRSTVWY"


def fetch(url, data=None):
    req = urllib.request.Request(url, data=data, headers=UA)
    return urllib.request.urlopen(req, timeout=300).read()


def run(cmd, cwd=None, env=None, inp=None):
    p = subprocess.run(cmd, cwd=cwd, env=env, input=inp, capture_output=True, text=True, timeout=600)
    return p.stdout


def main():
    work = Path(tempfile.mkdtemp(prefix="neo_process_"))
    rows = []
    # ---- download + verify the IEDB NetChop/NetCTL/NetCTLpan package -------------------------------------------------
    raw = fetch(TAR_URL)
    md5 = hashlib.md5(raw).hexdigest()
    assert md5 == TAR_MD5, md5
    with tarfile.open(fileobj=io.BytesIO(raw)) as t:
        t.extractall(work / "iedb", filter="data")
    root = work / "iedb" / "netchop"
    # gawk/mawk reject the negative field index of the original wrapper script: tolerant awk shim on PATH.
    shim = work / "shim"
    shim.mkdir()
    awk = shutil.which("mawk") or shutil.which("gawk") or shutil.which("awk")
    (shim / "awk").write_text('#!/bin/bash\nargs=()\nfor a in "$@"; do\n  a="${a//\\$(NF-2), \\$(NF-1), \\$NF/\\$(NF>2?NF-2:0), \\$(NF>1?NF-1:0), \\$NF}"\n  args+=("$a")\ndone\nexec %s "${args[@]}"\n' % awk)
    (shim / "awk").chmod(0o755)
    env = dict(os.environ, PATH=f"{shim}:{os.environ['PATH']}", NETCTL=str(root / "netctl_1_1_executable"), TMPDIR="/tmp")

    # ---- epytope matrices (BSD-3) -----------------------------------------------------------------------------------
    meta = json.loads(fetch("https://pypi.org/pypi/epytope/4.0.1/json"))
    sd = [u for u in meta["urls"] if u["packagetype"] == "sdist"][0]
    sraw = fetch(sd["url"])
    assert hashlib.sha256(sraw).hexdigest() == sd["digests"]["sha256"]
    with tarfile.open(fileobj=io.BytesIO(sraw)) as t:
        t.extractall(work / "epytope", filter="data")
    D = work / "epytope" / "epytope-4.0.1" / "epytope" / "Data" / "pssms"

    def load(rel, name):
        src = (D / rel).read_text()
        return ast.literal_eval(src.split("=", 1)[1].strip()), hashlib.sha256(src.encode()).hexdigest()

    tap9, h1 = load("smmtap/mat/smmtap_9.py", "smmtap_9")
    pri, h2 = load("proteasmm_i/mat/proteasmm_i_10.py", "proteasmm_i_10")
    prc, h3 = load("proteasmm_c/mat/proteasmm_c_10.py", "proteasmm_c_10")
    # ---- tap.logodds.mat identity check -----------------------------------------------------------------------------
    mat = {}
    cols = None
    for ln in (root / "netctl_1_1_executable/lib/data/tap.logodds.mat").read_text().splitlines():
        t = ln.split()
        if len(t) == 20 and t[0] == "A" and t[1] == "C":
            cols = t
        elif cols and len(t) == 22 and t[1] == "A":
            mat[int(t[0]) - 1] = {a: float(v) for a, v in zip(cols, t[2:])}
    ident = all(abs(mat[i][a] - tap9[i][a]) < 1e-9 for i in range(9) for a in AA)
    assert ident
    rows.append({"kind": "meta", "iedb_netchop_tar_md5": md5, "epytope_version": "4.0.1", "epytope_sdist_sha256": sd["digests"]["sha256"],
                 "matrix_file_sha256": {"smmtap_9": h1, "proteasmm_i_10": h2, "proteasmm_c_10": h3},
                 "tools": "NetCTL 1.1 (tappred_mat), NetCTLpan 1.1, NetChop 3.1 (C-term 3.0) from IEDB_NetChop-3.0; IEDB processing API",
                 "licence_note": "matrix values: epytope BSD-3-Clause; tool binaries/weights not committed; tool outputs are facts"})
    rows.append({"kind": "matrices", "smmtap_9": {str(k): v for k, v in tap9.items()},
                 "proteasmm_i_10": {str(k): v for k, v in pri.items()}, "proteasmm_c_10": {str(k): v for k, v in prc.items()}})
    rows.append({"kind": "tap_matrix_identity", "identical_to_netctl_tap_logodds_mat": ident})

    # ---- proteins ---------------------------------------------------------------------------------------------------
    testfsa = (root / "netctl_1_1_executable/test/test.fsa").read_text().splitlines()
    tseq = "".join(l.strip() for l in testfsa[1:])
    rows.append({"kind": "proteins", "m2": M2, "netctl_test": tseq})

    # ---- tappred_mat (original binary) on random 9-mers -------------------------------------------
    rnd = random.Random(31)
    peps = ["SYFPEITHI", "IHTIEPFYS"]
    for L in (9,):  # tappred_mat is a 9-mer tool (8-mers give no output, 10/11-mers use an internal multi-window rule); 8..11 come from NetCTLpan below
        peps += ["".join(rnd.choice(AA) for _ in range(L)) for _ in range(25)]
    pf = work / "peps.pep"
    pf.write_text("\n".join(peps) + "\n")
    out = run([str(root / "netctl_1_1_executable/bin/tappred_mat"), "-mat", str(root / "netctl_1_1_executable/lib/data/tap.logodds.mat"), str(pf)], env=env)
    got = [l.split() for l in out.splitlines() if l.strip() and not l.startswith("#")]
    assert len(got) == len(peps), (len(got), len(peps))
    for g in got:
        rows.append({"kind": "tappred", "peptide": g[2], "raw": float(g[3])})  # raw = sum score of the matrix tool (ln IC50 units; NetCTL negates it)

    # ---- NetChop C-term 3.0 per residue ------------------------------------------------------------------------------
    def fasta(seq):
        p = work / f"{hashlib.md5(seq.encode()).hexdigest()}.fsa"
        p.write_text(">p1\n" + seq + "\n")
        return str(p)

    def pred(args):
        return run([sys.executable, "-W", "ignore", "predict.py"] + args, cwd=root, env=env)

    for name, seq in (("m2", M2), ("netctl_test", tseq)):
        o = pred(["-m", "netchop", "-p", "0", "--noplot", fasta(seq)])
        sc = [float(l.split("\t")[2]) for l in o.splitlines() if re.match(r"^\d+\t[A-Z]\t", l)]
        assert len(sc) == len(seq)
        rows.append({"kind": "netchop", "protein": name, "method": "C-term 3.0", "scores": sc})

    # ---- NetCTLpan 1.1 for 8..11-mers ---------------------------------------------------------------------------------
    for name, seq, lens in (("m2", M2, (8, 9, 10, 11)), ("netctl_test", tseq, (9,))):
        for L in lens:
            o = pred(["-m", "netctlpan", "-a", "HLA-A02:01", "-l", str(L), "--noplot", fasta(seq)])
            n = 0
            for l in o.splitlines():
                t = l.split("\t")
                if len(t) >= 7 and t[0].isdigit():
                    rows.append({"kind": "netctlpan", "protein": name, "length": L, "start": int(t[0]), "peptide": t[1],
                                 "mhc": float(t[2]), "tap": float(t[3]), "cleavage": float(t[4]), "combined": float(t[5]),
                                 "weights": {"tap": 0.025, "cleavage": 0.225}})
                    n += 1
            assert n == len(seq) - L + 1, (name, L, n)

    # ---- the example shipped with NetCTL 1.1 ---------------------------------------------------------------------------
    pat = re.compile(r"\s*(\d+) ID \S+ pep (\w+) aff\s+(\S+) aff_rescale\s+(\S+) cle (\S+) tap\s+(\S+) COMB\s+(\S+)")
    for l in (root / "netctl_1_1_executable/test/test.out").read_text().splitlines():
        m = pat.match(l)
        if m:
            rows.append({"kind": "netctl_test", "start": int(m.group(1)), "peptide": m.group(2), "aff": float(m.group(3)),
                         "aff_rescale": float(m.group(4)), "cle": float(m.group(5)), "tap": float(m.group(6)),
                         "comb": float(m.group(7)), "weights": {"mhc": 1.0, "cleavage": 0.1, "tap": 0.05}, "supertype": "A1"})

    # ---- IEDB processing service -------------------------------------------------------------------------------------
    for prot in ("immuno", "constitutive"):
        for L in (8, 9, 10, 11):
            body = urllib.parse.urlencode({"method": "recommended", "proteasome": prot, "sequence_text": M2, "allele": "HLA-A*02:01", "length": L}).encode()
            o = fetch(IEDB_API, body).decode()
            for l in o.splitlines()[1:]:
                t = l.split("\t")
                rows.append({"kind": "iedb", "proteasome": prot, "length": L, "start": int(t[2]), "end": int(t[3]), "peptide": t[5],
                             "proteasome_score": float(t[6]), "tap_score": float(t[7]), "mhc_score": float(t[8]),
                             "processing_score": float(t[9]), "total_score": float(t[10]), "ic50": float(t[11])})

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(OUT, "wt", encoding="utf-8", compresslevel=9) as f:
        for r in rows:
            f.write(json.dumps(r, separators=(",", ":")) + "\n")
    print(len(rows), "rows ->", OUT, OUT.stat().st_size, "bytes")
    shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
