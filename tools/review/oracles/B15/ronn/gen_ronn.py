#!/usr/bin/env python3
"""RONN (Yang, Thomson, McNeil, Esnouf 2005 Bioinformatics 21:3369) through the BioJava `biojava-protein-disorder` module (JRONN 3.1, a Java refactoring of the C
RONN that "uses the same model data, therefore gives the same predictions"; source licence LGPL-2.1 / Apache-2.0 per the file headers) (audit R5-A6b).

usage: gen_ronn.py <work-dir> codegen <resource-dir>      downloads the plain-text sources and the ten model files (model0..9.rec) and copies the model files unchanged
       gen_ronn.py <work-dir> oracle  <out.tsv>           compiles ModelLoader / ORonnModel / RonnConstraint from source (javac, tiny slf4j stubs) with a driver that does
                                                            exactly ORonn.call() (ten models, summed in float, divided by 10) and prints the Java floats
Sources: https://raw.githubusercontent.com/biojava/biojava/master/biojava-protein-disorder/src/main/{java,resources}/org/biojava/nbio/ronn/ . The shipped
class files are not used.
"""
import os, subprocess, sys, urllib.request

BASE = "https://raw.githubusercontent.com/biojava/biojava/master/biojava-protein-disorder/src/main/"
PKG = "org/biojava/nbio/ronn/"
JAVA = ["ModelLoader.java", "ORonnModel.java", "RonnConstraint.java"]
MODELS = [f"model{i}.rec" for i in range(10)]

work = sys.argv[1]
mode = sys.argv[2]
out = sys.argv[3]

def fetch(kind, name):
    dst = os.path.join(work, "src", PKG, name)
    if not os.path.exists(dst):
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        req = urllib.request.Request(BASE + kind + "/" + PKG + name, headers={"User-Agent": "Seqeron-review/1.0"})
        with urllib.request.urlopen(req) as r, open(dst, "wb") as f:
            f.write(r.read())
    return dst

for n in JAVA: fetch("java", n)
for n in MODELS: fetch("resources", n)

if mode == "codegen":
    os.makedirs(out, exist_ok=True)
    import re
    t = open(os.path.join(work, "src", PKG, "RonnConstraint.java")).read()
    body = t[t.index("Blosum62 = new short[][]"):t.index("public static enum Threshold")]
    nums = [int(x) for x in re.findall(r"-?\d+", body.split("{", 1)[1])]
    assert len(nums) == 400
    print("RonnBlosum rows (query residue x prototype residue, order ACDEFGHIKLMNPQRSTVWY):")
    for i in range(20): print("        " + ", ".join(map(str, nums[i * 20:(i + 1) * 20])) + ",")
    for n in MODELS:
        data = open(os.path.join(work, "src", PKG, n), "rb").read()
        open(os.path.join(out, n), "wb").write(data)
    sys.exit()

SEQS = [
    ("r19", "MKTAYIAKQRQISFVKSHF"),            # shortest the model can score (the API requires > 19)
    ("r20", "MKTAYIAKQRQISFVKSHFS"),
    ("r25", "GSHMLEDPAKRQEEEKKDDNGSGS"+"A"),
    ("r40", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV"),
    ("r60", "MSDKIIHLTDDSFDTDVLKADGAILVDFWAEWCGPCKMIAPILDEIADEYQGKLTVAKLNIDQNPG"[:60]),
    ("r77", "MGSSHHHHHHSSGLVPRGSHMASMTGGQQMGRGSEFELRRQACGRTRAPPPPPLRSGCGSDSEEEGPPGAAGG"),
    ("rdis", "MSEEEEDDDKKKPPSSGGSSEEDDKKKEEPPGGSSNNQQEEDDPPSSKKRRGGEEDD"),
    ("rord", "MKVLAAGIVGLVAAVTLPQAHAEEIRVFLGSLQPGLIQVYDNGKPVTRDL"),
    ("rx", "MKTAYIAKQRQISFVKSHFSXBJOURQLEERLGLIEVQAPILSRV"),
    ("r110", "MSDKIIHLTDDSFDTDVLKADGAILVDFWAEWCGPCKMIAPILDEIADEYQGKLTVAKLNIDQNPGTAPKYGIRGIPTLLLFKNGEVAATKVGALSKGQLKEFLDANLAGSGSGHMHHHHHH"[:110]),
]
DISORDER = ["0.53", "0.5", "0.7"]

stubs = {
    "org/slf4j/Logger.java": "package org.slf4j; public interface Logger { void error(String m, Object... a); void warn(String m, Object... a); void info(String m, Object... a); }",
    "org/slf4j/LoggerFactory.java": "package org.slf4j; public class LoggerFactory { public static Logger getLogger(Class<?> c) { return new Logger() { public void error(String m, Object... a) { System.err.println(m); } public void warn(String m, Object... a) { } public void info(String m, Object... a) { } }; } }",
}
driver = r'''package org.biojava.nbio.ronn;
public class Driver {
  public static void main(String[] a) throws Exception {
    ModelLoader l = new ModelLoader(); l.loadModels();
    if (a[0].equals("dump")) {
      StringBuilder sb = new StringBuilder();
      for (int i = 0; i < 10; i++) { float[] t = RonnConstraint.Threshold.getTreshold(i); sb.append("T\t").append(i); for (float v : t) sb.append('\t').append(Float.toString(v)); sb.append('\n'); }
      for (int i = 0; i < 20; i++) { sb.append("B"); for (int j = 0; j < 20; j++) sb.append('\t').append(RonnConstraint.Blosum62[i][j]); sb.append('\n'); }
      sb.append("I"); for (short s : RonnConstraint.INDEX) sb.append('\t').append(s); sb.append('\n');
      System.out.print(sb);
      return;
    }
    float disorder = Float.parseFloat(a[0]);
    for (int k = 1; k < a.length; k++) {
      String seq = a[k];
      float[] cum = null;
      for (int m = 0; m < 10; m++) {
        float[] s = new ORonnModel(seq, l.getModel(m), disorder).detect();
        if (cum == null) { cum = s; continue; }
        for (int i = 0; i < s.length; i++) cum[i] += s[i];
      }
      StringBuilder sb = new StringBuilder();
      for (int i = 0; i < cum.length; i++) { if (i > 0) sb.append(','); sb.append(Float.toString(cum[i] / 10)); }
      System.out.println(sb);
    }
  }
}
'''
build = os.path.join(work, "build")
os.makedirs(build, exist_ok=True)
files = []
for path, text in stubs.items():
    p = os.path.join(work, "stubs", path); os.makedirs(os.path.dirname(p), exist_ok=True); open(p, "w").write(text); files.append(p)
dp = os.path.join(work, "drv", PKG, "Driver.java"); os.makedirs(os.path.dirname(dp), exist_ok=True); open(dp, "w").write(driver); files.append(dp)
files += [os.path.join(work, "src", PKG, n) for n in JAVA]
subprocess.run(["javac", "-nowarn", "-d", build] + files, check=True)
cp = build + os.pathsep + os.path.join(work, "src")   # model*.rec are found next to the classes via getResourceAsStream
run = lambda args: subprocess.run(["java", "-cp", cp, "org.biojava.nbio.ronn.Driver"] + args, check=True, capture_output=True, text=True).stdout
with open(out, "w", newline="\n") as f:
    f.write("# id\tsequence\tdisorder prior\tmean score per residue (Java float, Float.toString; ORonn.call(): ten ORonnModel.detect() summed in float, / 10)\n")
    for d in DISORDER:
        lines = run([d] + [s for _, s in SEQS]).strip().split("\n")
        for (sid, seq), line in zip(SEQS, lines):
            f.write(f"{sid}\t{seq}\t{d}\t{line}\n")
    f.write("# dump of RonnConstraint (T = thresholds mu0 mu1 sigma0 sigma1, B = Blosum62 in RONN residue order ACDEFGHIKLMNPQRSTVWY, I = INDEX A..Y)\n")
    for line in run(["dump"]).strip().split("\n"):
        f.write("@" + line + "\n")
