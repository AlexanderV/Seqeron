#!/usr/bin/env python3
"""Programmatic diff oracle for the Bowtie 2 LOCAL-mode BowtieMapq2 table (unique.h, class BowtieMapq2 -- named V3 in older releases).
Usage: bowtie2_local_mapq_oracle.py UNIQUE_H_TEXT OUT.jsonl
The local branch (`// Local alignment` ... end of the else-block) is extracted from the fetched TEXT and transliterated
line by line to Python by strict regexes (anything not recognised aborts); the C++ is never compiled or run.
(double)0.8f literals are rounded to float32 like the C++ source. One jsonl row per grid point:
{"best", "second" (null = no second-best), "scMin", "perfect", "mapq"}."""
import re, sys, json, struct, random

src = open(sys.argv[1], encoding="utf-8", errors="replace").read().split("\n")
start = next(i for i, l in enumerate(src) if l.strip() == "// Local alignment")
body, depth = [], 1                       # we are inside the `} else {` block of `if(sc_.monotone)`
for l in src[start + 1:]:
    depth += l.count("{") - l.count("}")
    if depth <= 0:
        break
    body.append(l)

def f32(x): return struct.unpack("f", struct.pack("f", x))[0]
def cond(c):
    c = re.sub(r"\(double\)(\d+\.\d+)f", lambda m: repr(f32(float(m.group(1)))), c)
    return c.strip().replace("&&", " and ").replace("||", " or ")

py, ind = [], 1
for raw in body:
    l = raw.split("//")[0].strip()
    if not l or l.startswith("assert_"):
        continue
    m = re.fullmatch(r"\}?\s*else if\s*\((.*)\)\s*\{", l)
    if m: ind = max(ind - (1 if l.startswith("}") else 0), 1); py.append("    " * ind + f"elif {cond(m.group(1))}:"); ind += 1; continue
    m = re.fullmatch(r"\}\s*else\s*\{", l)
    if m: ind -= 1; py.append("    " * ind + "else:"); ind += 1; continue
    m = re.fullmatch(r"if\s*\((.*)\)\s*\{", l)
    if m: py.append("    " * ind + f"if {cond(m.group(1))}:"); ind += 1; continue
    if l == "}": ind -= 1; continue
    m = re.fullmatch(r"(else if|if)\s*\((.*)\)\s*ret = (\d+);", l)
    if m: py.append("    " * ind + f"{'elif' if m.group(1) == 'else if' else 'if'} {cond(m.group(2))}: ret = {m.group(3)}"); continue
    m = re.fullmatch(r"else\s+ret = (\d+);", l)
    if m: py.append("    " * ind + f"else: ret = {m.group(1)}"); continue
    m = re.fullmatch(r"secbest = .*", l)
    if m: continue
    if l.startswith("s.paired() ?") or l.startswith("s.bestUnchosenCScore"):
        continue
    m = re.fullmatch(r"TAlScore bestdiff = abs\(abs\(static_cast<long>\(best\)\)-abs\(static_cast<long>\(secbest\)\)\);", l)
    if m: py.append("    " * ind + "bestdiff = abs(abs(best) - abs(secbest))"); continue
    m = re.fullmatch(r"if\s*\(!hasSecbest\)\s*\{", l)
    raise SystemExit("unrecognised line: " + raw)
# the first block is `if(!hasSecbest) {` -> handled by the generic `if (...) {` rule with cond `!hasSecbest`
code = "def mapq(best, secbest, scMin, scPer):\n    hasSecbest = secbest is not None\n    diff = max(1, scPer - scMin)\n    bestOver = best - scMin\n    ret = 0\n" + \
       "\n".join(py).replace("if !hasSecbest:", "if not hasSecbest:") + "\n    return ret\n"
ns = {}
exec(code, ns)                            # generated only from strictly matched lines above
mapq = ns["mapq"]

rng = random.Random(20261204)
rows = []
F = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.1, 0.2, 0.84, 0.68, 0.88, 0.67]
for perfect in (50, 150, 300):
    for scMin in (19, 56, 20 + int(8 * __import__("math").log(perfect // 2))):
        if scMin >= perfect: continue
        diff = max(1, perfect - scMin)
        bests = {scMin, perfect, scMin + diff // 2}
        for f in F:
            t = f32(f) * diff
            c = int(t) if t == int(t) else int(t) + 1
            for d in (-1, 0, 1): bests.add(min(perfect, max(scMin, scMin + c + d)))
        bests |= {rng.randint(scMin, perfect) for _ in range(2)}
        for best in sorted(bests):
            rows.append((best, None, scMin, perfect))
            seconds = {best, best - 1, best + 1, scMin - 1, scMin, perfect}
            for f in F:
                t = f32(f) * diff
                c = int(t) if t == int(t) else int(t) + 1
                for d in (-1, 0): seconds |= {best - (c + d), best + (c + d)}
            seconds |= {rng.randint(scMin, perfect) for _ in range(3)}
            for sec in sorted(s for s in seconds if scMin - 1 <= s <= perfect):
                rows.append((best, sec, scMin, perfect))
with open(sys.argv[2], "w") as f:
    for best, sec, scMin, perfect in rows:
        f.write(json.dumps({"best": best, "second": sec, "scMin": scMin, "perfect": perfect, "mapq": mapq(best, sec, scMin, perfect)}) + "\n")
print(len(rows), "rows;\n" + code[:1500], file=sys.stderr)
