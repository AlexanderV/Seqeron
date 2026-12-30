#!/usr/bin/env python3
"""IsUnstruct 2.02 (Lobanov & Galzitskaya 2011 FEBS Lett 585:1; http://bioinfo.protres.ru/IsUnstruct/IsUnstruct_2.02.tar.gz, plain-text C++ source)
(audit R5-A6.3).

usage: gen_isunstruct.py <dir with pred_del.cpp, pred_del.hpp> codegen   > DisorderPredictor.IsUnstruct.Parameters.cs fragment
       gen_isunstruct.py <dir> oracle  <testdata-dir>                    writes isunstruct_oracle.tsv

codegen: extracts, from the UNMODIFIED pred_del.cpp, the parameter rows sp[pattern 0..2][k = 1] of SetPoten (the released default k = 1 of is_unstruct.cpp:
`opt_type = 1`) and the 171 patterns of pt_all.
oracle: builds driver.cpp (below; links the unmodified pred_del.cpp, calls SetPoten(pat, 1), SEQ_AC::LoadFasta, Predict and prints plp with %.17g and the
pattern flag ept > E_PATTERN/2) with g++ (compiled from source; the shipped binary is not used) and runs it on the test sequences.
"""
import os, re, subprocess, sys

src = sys.argv[1]
mode = sys.argv[2]
text = open(os.path.join(src, "pred_del.cpp"), encoding="latin-1").read()

def rows():
    body = text[text.index("static SP sp[3][K_MAX]"):]
    body = body[:body.index("int i;")]
    groups = re.findall(r"\{\{\{(.*?)\}\},\s*//|\{\{(.*?)\}\},\s*//", body, re.S)
    out = []
    for m in re.finditer(r"\{\{\{?\s*([-0-9., \n]+?)\},\s*([-0-9.]+),\s*([-0-9.]+),\s*([-0-9.]+),?\s*\}", body):
        out.append(([float(v) for v in m.group(1).split(",")], float(m.group(2)), float(m.group(3)), float(m.group(4))))
    return out  # 15 rows: pat-major, k-minor

def patterns():
    block = text[text.index("PATTERN pt_all[GPT]"):text.index("struct SP")]
    return re.findall(r'\{\s*(\d+),\s*"([A-Z]+)"\s*\}', block)

if mode == "codegen":
    r = rows()
    assert len(r) == 15, len(r)
    for pat in range(3):
        e, a, n, c = r[pat * 5 + 1]
        print(f"// pattern option {pat}: " + ", ".join(f"{v:.4f}" for v in e) + f"; a_init {a}, fs_n {n}, fs_c {c}")
    pts = patterns()
    assert len(pts) == 171 and all(int(l) == len(p) for l, p in pts)
    print(", ".join('"' + p + '"' for _, p in pts))
    sys.exit()

out = sys.argv[3]
driver = r'''#include "pred_del.hpp"
int main(int argc, char **argv)
{
  SetPoten(atoi(argv[1]), 1);
  SEQ_AC sa;
  static char buf[200000];
  snprintf(buf, sizeof buf, ">x\n%s\n", argv[2]);
  sa.LoadFasta(buf);
  Predict(sa);
  for (int i = 0; i < Length(sa); i++) printf("%s%.17g:%d", i ? "," : "", sa[i].plp, sa[i].ept > E_PATTERN / 2 ? 1 : 0);
  printf("\n");
  return 0;
}
'''
import tempfile
with tempfile.TemporaryDirectory() as t:
    open(os.path.join(t, "driver.cpp"), "w").write(driver)
    subprocess.run(["g++", "-O2", "-I", src, "-o", os.path.join(t, "driver"), os.path.join(t, "driver.cpp"), os.path.join(src, "pred_del.cpp")], check=True)
    SEQS = {
        "p53_TAD": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP",
        "asyn": "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA",
        "ubiquitin": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",
        "his_tag_ubq": "MGSSHHHHHHSSGLVPRGSH" + "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",
        "tev_internal": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG" * 2 + "ENLYFQGS" + "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG" * 2,
        "poly_E": "E" * 40,
        "poly_I": "I" * 40,
        "unk_and_gly": "XBZUOJGGGGGGGGGGGGGGGGGGGGXXXXKKKKKKKKKKK",
        "single": "M",
        "pair": "MK",
        "gfp_tail_hhhhhh": "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQHDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGIKVNFKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITHGMDELYKLEHHHHHH",
    }
    with open(os.path.join(out, "isunstruct_oracle.tsv"), "w") as f:
        f.write("# name\tpattern option\tsequence\tper-residue 'plp:pattern-flag' (IsUnstruct 2.02 pred_del.cpp compiled from source, SetPoten(option, 1), %.17g)\n")
        for pat in (0, 1, 2):
            for n, s in SEQS.items():
                o = subprocess.run([os.path.join(t, "driver"), str(pat), s], capture_output=True, text=True, check=True).stdout.strip()
                f.write(f"{n}\t{pat}\t{s}\t{o}\n")
print("ok")
