#!/usr/bin/env python3
"""DISOPRED 3.1 oracle (Jones, Cozzetto 2015 Bioinformatics 31:857-863; Jones & Cozzetto) from the programs compiled from the public source (build_disopred.sh):
disopred2 (SVM-style linear classifiers + filter), diso_neu_net (neural network), diso_neighb (nearest neighbour), combine (combination network),
svm-predict (LIBSVM 3.17, protein-binding model) and the Perl post-processing of run_disopred.pl.

The real data files are licence-restricted (own research use, no redistribution) and the nearest-neighbour library dso_lib is not reachable (HTTP 503), so the committed
oracle uses SYNTHETIC data of the real topology (this script writes them, seeded) and synthetic profiles (seq2mtx single-sequence PSSMs and noisy variants of them).

usage: gen_disopred3_oracle.py <work-dir> <out-dir> [<real-data-dir>]
  <work-dir> holds bin/ (build_disopred.sh) and bin/seq2mtx (../disomine/build_psipred.sh)
  <out-dir>/data/    synthetic data directory (Nweights.dat, Mweights.dat, Cweights.dat, 2weights.dat, linScale.dat, weights.dat.nmr_nonpdb, weights_comb.dat,
                     ProtBind_IDR_Model.dat, dso.lst, dso_lib/*.dso)
  <out-dir>/mtx/<id>.mtx            the input profiles
  [<real-data-dir>] the data/ directory of the DISOPRED distribution: the same cases are also run with its REAL weights (and the synthetic dso.lst / library, the real
                     library being unreachable) into <out-dir>/oracle_real/ (licence-restricted, never committed)
  <out-dir>/oracle/<id>.{diso2,nndiso,dnb,diso,pbdat}   the output files of the programs (run_disopred.pl names), and <id>.rate<N>.diso2 for other false-positive rates
"""
import os, random, re, shutil, subprocess, sys

SEQS = [
    ("q14", "MKTAYIAKQRQISF"),
    ("q30", "GSHMLEDPAKRQLLKAVGDGSWTEELQKHY"),
    ("q120", "MSDKIIHLTDDSFDTDVLKADGAILVDFWAEWCGPCKMIAPILDEIADEYQGKLTVAKLNIDQNPGTAPKYGIRGIPTLLLFKNGEVAATKVGALSKGQLKEFLDANLAGSGSGHMHHHHHHSSGLVPRGSHM"),
    ("q250", ("MGSSHHHHHHSSGLVPRGSHMASMTGGQQMGRGSEFELRRQACGRTRAPPPPPLRSGCGSDSEEEGPPGAAGG" * 4)[:250]),
]
RATES = (1, 5, 10)

def w(r, n, scale):
    return [round(r.uniform(-scale, scale), 5) for _ in range(n)]

def write_lines(path, values):
    with open(path, "w", newline="\n") as f:
        for v in values: f.write(f"{v}\n")

def synth_data(d):
    r = random.Random(20261230)
    os.makedirs(os.path.join(d, "dso_lib"), exist_ok=True)
    write_lines(os.path.join(d, "Nweights.dat"), [0.4] + w(r, 315, 0.6))
    write_lines(os.path.join(d, "Mweights.dat"), [-0.3] + w(r, 300, 0.6))
    write_lines(os.path.join(d, "Cweights.dat"), [0.2] + w(r, 315, 0.6))
    write_lines(os.path.join(d, "2weights.dat"), [-0.8] + [round(abs(x), 5) for x in w(r, 15, 0.12)])
    # linScale: 20 gains, 20 offsets, 10 thresholds (descending, one per false-positive rate 1..10 %)
    write_lines(os.path.join(d, "linScale.dat"), [round(0.0012 + 0.0003 * r.random(), 7) for _ in range(20)] + w(r, 20, 0.15) + [0.8, 0.7, 0.62, 0.55, 0.5, 0.45, 0.4, 0.35, 0.3, 0.25])
    write_lines(os.path.join(d, "weights.dat.nmr_nonpdb"), w(r, 55 * 337 + 2 * 55 + 57, 0.4))
    write_lines(os.path.join(d, "weights_comb.dat"), w(r, 15 * 60 + 2 * 15 + 17, 1.2))
    # protein-binding LIBSVM model: 14 support vectors of the 324 sparse features (profile window values around 0.5, the flag, the region features, the composition)
    svs = []
    for k in range(14):
        nodes = [(i + 1, round(min(1.0, max(0.01, r.gauss(0.66 if k < 7 else 0.52, 0.16))), 6)) for i in range(300) if r.random() < 0.92]
        if r.random() < 0.3: nodes.append((301, 1))
        nodes += [(302 + t, round(r.random(), 6)) for t in range(3) if r.random() < 0.6]
        nodes += [(305 + t, round(r.random() * 0.25, 6)) for t in range(20) if r.random() < 0.5]
        svs.append(((1 if k < 7 else -1) * round(r.uniform(0.5, 4.0), 6), nodes))
    with open(os.path.join(d, "ProtBind_IDR_Model.dat"), "w", newline="\n") as f:
        f.write("svm_type c_svc\nkernel_type rbf\ngamma 0.25\nnr_class 2\ntotal_sv 14\nrho 0.0\nlabel 1 -1\nprobA -9.0\nprobB 0.0\nnr_sv 7 7\nSV\n")
        for c, nodes in svs: f.write(f"{c} " + " ".join(f"{i}:{v}" for i, v in nodes) + " \n")
    # nearest-neighbour library: 6 entries, a header line, then one line per residue (residue at column 5, disorder flag at column 7, 20 scores from column 15)
    ids = [f"syn{k}" for k in range(6)]
    with open(os.path.join(d, "dso.lst"), "w", newline="\n") as f:
        for i in ids: f.write(i + "\n")
    for k, i in enumerate(ids):
        n = r.randint(40, 90)
        with open(os.path.join(d, "dso_lib", i + ".dso"), "w", newline="\n") as f:
            f.write(f"{i} len {n}\n")
            for p in range(n):
                aa = "-" if r.random() < 0.05 else r.choice("ACDEFGHIKLMNPQRSTVWY")
                flag = "*" if (p // 12) % 2 == 0 else "."
                f.write(f"{p + 1:5d}{aa} {flag}       " + "".join(f"{r.randint(-300, 700):6d}" for _ in range(20)) + "\n")

def seq2mtx(work, seq, path, tmp):
    fa = os.path.join(tmp, "x.fa"); open(fa, "w").write(f">x\n{seq}\n")
    with open(path, "w") as f: subprocess.run([f"{work}/bin/seq2mtx", fa], stdout=f, check=True)

def noisy(path_in, path_out, seed):
    """Perturb the 20 scored columns (a stand-in for a PSI-BLAST profile): the layout (14 header lines, 26 columns, -32768 fillers) is that of seq2mtx / makemat."""
    r = random.Random(seed)
    lines = open(path_in).read().split("\n")
    out = lines[:14]
    for ln in lines[14:]:
        if not ln.strip(): continue
        t = ln.split()
        out.append("  ".join(t[j] if t[j] == "-32768" else str(max(-900, min(1200, int(t[j]) + r.randint(-450, 650)))) for j in range(len(t))) + "  ")
    open(path_out, "w", newline="\n").write("\n".join(out) + "\n")

def driver_from_script(script_text):
    """run_disopred.pl minus the PSI-BLAST / makemat part (the profile is given), with the exe / data / library directories taken from the environment."""
    s = script_text
    a = s.index('print "Running PSI-BLAST search ...')
    b = s.index('my @exts = (')
    s = s[:a] + 'my $mtx_fn = abs_path($ARGV[1]);\nmy $args;\n\n' + s[b:]
    s = s.replace('my $EXE_DIR = abs_path(join \'/\', $dir, "bin");', 'my $EXE_DIR = $ENV{DISO_EXE_DIR};')
    s = s.replace('my $DATA_DIR = abs_path(join \'/\', $dir,"data");', 'my $DATA_DIR = $ENV{DISO_DATA_DIR};')
    s = s.replace('$ENV{DSO_LIB_PATH} = join \'/\', abs_path($dir), "dso_lib/";', '$ENV{DSO_LIB_PATH} = $ENV{DISO_LIB_DIR};')
    s = s.replace('if ( scalar @ARGV != 1)', 'if ( scalar @ARGV != 2)')
    assert "$ENV{DISO_EXE_DIR}" in s and "$ENV{DISO_DATA_DIR}" in s and "DISO_LIB_DIR" in s and "$ARGV[1]" in s
    s = s.replace('die "[$0] ERROR: Input file $ARGV[0] does not exist\\n"  if !-e $ARGV[0];', '')
    s = s.replace('die "[$0] ERROR: Input file $ARGV[0] does not look like a text file\\n"  if !-T $ARGV[0];', '')
    s = s.replace('my $fasta_fn = abs_path($ARGV[0]);', 'my $fasta_fn = $ARGV[0];')
    s = s.replace('my ($out_dir, $base) = (dirname($fasta_fn), basename($fasta_fn));', 'my ($out_dir, $base) = (dirname($fasta_fn), basename($fasta_fn));')
    return s

def run_case(work, script, data, libdir, mtx, out, sid):
    env = dict(os.environ, DISO_EXE_DIR=f"{work}/bin", DISO_DATA_DIR=data + "/", DISO_LIB_DIR=libdir + "/")
    fasta = os.path.join(out, sid + ".fasta")
    open(fasta, "w").write(">x\nA\n")
    subprocess.run(["perl", script, fasta, mtx], env=env, check=True, stdout=subprocess.DEVNULL)
    os.remove(fasta)

def main():
    work, out = sys.argv[1], sys.argv[2]
    real = sys.argv[3] if len(sys.argv) > 3 else None
    data = os.path.join(out, "data"); mtxd = os.path.join(out, "mtx"); orc = os.path.join(out, "oracle")
    for d in (data, mtxd, orc): os.makedirs(d, exist_ok=True)
    synth_data(data)
    tmp = os.path.join(work, "tmp"); os.makedirs(tmp, exist_ok=True)
    script_text = open(os.path.join(work, "disopred-src", "run_disopred.pl")).read()
    script = os.path.join(work, "run_disopred_given_mtx.pl")
    open(script, "w").write(driver_from_script(script_text))
    cases = []
    for sid, seq in SEQS:
        p = os.path.join(mtxd, sid + ".mtx"); seq2mtx(work, seq, p, tmp); cases.append(sid)
    for sid, seq in SEQS[1:]:
        p = os.path.join(mtxd, sid + "n.mtx"); noisy(os.path.join(mtxd, sid + ".mtx"), p, hash(sid) % 1000 + 7); cases.append(sid + "n")
    for sid in cases:
        run_case(work, script, data, data + "/dso_lib", os.path.join(mtxd, sid + ".mtx"), orc, sid)
        # the script writes next to its first argument: <base>.diso (combined), .diso2, .nndiso, .dnb, .in_svm_dat, .out_svm_dat, .pbdat
        for rate in RATES:
            if rate == 5: continue
            with open(os.path.join(orc, f"{sid}.rate{rate}.diso2"), "w") as f:
                subprocess.run([f"{work}/bin/disopred2", os.path.join(orc, "tmp_" + sid), os.path.join(mtxd, sid + ".mtx"), data + "/", str(rate)], check=True, stdout=subprocess.DEVNULL)
                f.write(open(os.path.join(orc, "tmp_" + sid + ".diso")).read())
            for ext in ("diso", "horiz_d"):
                try: os.remove(os.path.join(orc, "tmp_" + sid + "." + ext))
                except FileNotFoundError: pass
        for ext in ("horiz_d",):
            try: os.remove(os.path.join(orc, sid + "." + ext))
            except FileNotFoundError: pass

    if real:
        rd = os.path.join(out, "realdata"); ro = os.path.join(out, "oracle_real"); os.makedirs(rd, exist_ok=True); os.makedirs(ro, exist_ok=True)
        for name in os.listdir(real):
            if name != "dso.lst": shutil.copy(os.path.join(real, name), os.path.join(rd, name))
        shutil.copy(os.path.join(data, "dso.lst"), os.path.join(rd, "dso.lst"))
        for sid in ("q30", "q120n", "q250n"):
            run_case(work, script, rd, data + "/dso_lib", os.path.join(mtxd, sid + ".mtx"), ro, sid)

main()
